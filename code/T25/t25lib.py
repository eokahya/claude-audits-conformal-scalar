"""
t25lib.py -- T25 (sequential pass): exact operator algebra for local kernels on de Sitter (conformal coordinates).

Purpose
    Evaluate, exactly in D, the local part of an external operator X acting on a localized power of 1/y,
        X [ sum_m P_m (Box/H^2)^m ] (delta^D(x-x')/a^D),
    and decompose the result on a fixed basis of local structures.

Representation
    A local kernel  K(x,x') = sum c(eta) d0^i Lap^j delta^D(x-x')  acts on a test function phi(x') as the
    differential operator  phi -> sum c d0^i Lap^j phi .  A factor a(eta')^r of the external operator is
    constant for the x-derivatives and the delta function sets eta' = eta, so it acts as multiplication by
    a^r placed to the RIGHT of every x-derivative ("kernel rule", paper's (151) and prior audit Ch. 8):
        c a^p a'^r Dop[ g(eta) delta^D(x-x') ]   ->   phi -> c a^p Dop[ g a^r phi ] .
    Operators are stored normal ordered,  Op = { (i, j): AFun },  meaning  sum AFun(a) d0^i Lap^j  with the
    coefficient function to the left.  AFun = { s: c } means sum_s c a^s with symbolic exponents s (linear in D)
    and coefficients c rational in D and polynomial in H.  d0 acts on coefficient functions through
    d0 a = H a^2 (a = -1/(H eta)), i.e.  d0 a^s = s H a^(s+1);  Lap commutes with every function of eta.

    Box = -a^-2 d0^2 - (D-2) H a^-1 d0 + a^-2 Lap   (Paper B (55)).

Basis of local structures (every structure X delta with n flat derivatives carries a^(2-n) H^(4-n)):
    n=0: S3 = H^4 a^2                         n=1: S6 = H^3 a d0
    n=2: S2 = H^2 a^2 Box,  S4 = H^2 Lap       n=3: S5 = H a d0 Box,  S9 = H a^-1 Lap d0
    n=4: S1 = a^2 Box^2,  S7 = Lap Box,  S8 = a^-2 Lap^2
    n=5: Q1 = a d0 Box^2/H,  Q2 = a^-1 Lap d0 Box/H,  Q3 = a^-3 Lap^2 d0/H
    n=6: R1 = a^2 Box^3/H^2,  R2 = Lap Box^2/H^2,  R3 = a^-2 Lap^2 Box/H^2,  R4 = a^-4 Lap^3/H^2
    (S1..S9 as in T10/T23; Q, R only occur in single rows and must cancel in the Totals.)
    The decomposition is triangular in the leading monomial and is exact.

Expected: used as a module by derived.py and the check scripts.
"""
import sympy as sp

D = sp.Symbol('D')
H = sp.Symbol('H', positive=True)


def _cs(e):
    """canonical simplification of a coefficient (rational in D, polynomial in H)."""
    e = sp.together(sp.expand(e))
    return sp.factor(e) if e != 0 else sp.Integer(0)


class AFun:
    """sum_s c_s a^s ;  dict exponent -> coefficient."""
    __slots__ = ('t',)

    def __init__(self, t=None):
        self.t = {}
        if t:
            for s, c in t.items():
                self._add(sp.expand(s), c)

    def _add(self, s, c):
        s = sp.expand(s)
        for k in list(self.t):
            if sp.expand(k - s) == 0:
                v = sp.expand(self.t[k] + c)
                if v == 0:
                    del self.t[k]
                else:
                    self.t[k] = v
                return
        if sp.expand(c) != 0:
            self.t[s] = sp.expand(c)

    def __add__(self, o):
        r = AFun(self.t)
        for s, c in o.t.items():
            r._add(s, c)
        return r

    def __mul__(self, o):
        if not isinstance(o, AFun):
            return AFun({s: c * o for s, c in self.t.items()})
        r = AFun()
        for s1, c1 in self.t.items():
            for s2, c2 in o.t.items():
                r._add(s1 + s2, c1 * c2)
        return r

    def d0(self):
        """d0 (sum c a^s) = sum c s H a^(s+1)."""
        r = AFun()
        for s, c in self.t.items():
            r._add(s + 1, c * s * H)
        return r

    def iszero(self):
        return all(sp.simplify(c) == 0 for c in self.t.values())

    def simplify(self):
        r = AFun()
        for s, c in self.t.items():
            v = _cs(c)
            if v != 0:
                r.t[sp.expand(s)] = v
        return r


def apow(s, c=1):
    return AFun({s: c})


class Op:
    """sum AFun_{ij}(a) d0^i Lap^j  (coefficients on the left)."""
    __slots__ = ('t',)

    def __init__(self, t=None):
        self.t = dict(t) if t else {}

    def __add__(self, o):
        r = Op(self.t)
        for k, v in o.t.items():
            r.t[k] = r.t[k] + v if k in r.t else v
        return r

    def scale(self, c):
        return Op({k: v * c for k, v in self.t.items()})

    def __matmul__(self, o):
        """composition self o o."""
        r = {}
        for (i, j), f in self.t.items():
            for (k, l), g in o.t.items():
                gr = g
                binom = 1
                for rr in range(0, i + 1):
                    if rr > 0:
                        gr = gr.d0()
                        binom = binom * (i - rr + 1) // rr
                    if not gr.t:
                        break
                    key = (i - rr + k, j + l)
                    term = (f * gr) * binom
                    r[key] = r[key] + term if key in r else term
        return Op(r)

    def simplify(self):
        out = {}
        for k, v in self.t.items():
            vv = v.simplify()
            if vv.t:
                out[k] = vv
        return Op(out)


def mul(afun):
    return Op({(0, 0): afun})


ONE = mul(apow(0))
D0 = Op({(1, 0): apow(0)})
LAP = Op({(0, 1): apow(0)})
BOX = Op({(2, 0): apow(-2, -1), (1, 0): apow(-1, -(D - 2) * H), (0, 1): apow(-2, 1)})


def power(op, m):
    r = ONE
    for _ in range(m):
        r = op @ r
    return r


# ----------------------------------------------------------------------------------------------------------
# Basis structures
# ----------------------------------------------------------------------------------------------------------
def _structures():
    B1 = BOX
    B2 = BOX @ BOX
    B3 = BOX @ B2
    S = {
        'S3': mul(apow(2, H**4)),
        'S6': mul(apow(1, H**3)) @ D0,
        'S2': mul(apow(2, H**2)) @ B1,
        'S4': LAP.scale(H**2),
        'S5': mul(apow(1, H)) @ D0 @ B1,
        'S9': mul(apow(-1, H)) @ LAP @ D0,
        'S1': mul(apow(2)) @ B2,
        'S7': LAP @ B1,
        'S8': mul(apow(-2)) @ LAP @ LAP,
        'Q1': mul(apow(1, 1 / H)) @ D0 @ B2,
        'Q2': mul(apow(-1, 1 / H)) @ LAP @ D0 @ B1,
        'Q3': mul(apow(-3, 1 / H)) @ LAP @ LAP @ D0,
        'R1': mul(apow(2, 1 / H**2)) @ B3,
        'R2': LAP @ B2.scale(1 / H**2),
        'R3': mul(apow(-2, 1 / H**2)) @ LAP @ LAP @ B1,
        'R4': mul(apow(-4, 1 / H**2)) @ LAP @ LAP @ LAP,
    }
    return {k: v.simplify() for k, v in S.items()}


STRUCT = _structures()
# leading monomial (i, j) of each structure; processing order: decreasing n = i + 2j, then decreasing i
LEAD = {'R1': (6, 0), 'R2': (4, 1), 'R3': (2, 2), 'R4': (0, 3),
        'Q1': (5, 0), 'Q2': (3, 1), 'Q3': (1, 2),
        'S1': (4, 0), 'S7': (2, 1), 'S8': (0, 2),
        'S5': (3, 0), 'S9': (1, 1),
        'S2': (2, 0), 'S4': (0, 1),
        'S6': (1, 0), 'S3': (0, 0)}
ORDER = sorted(LEAD, key=lambda k: (-(LEAD[k][0] + 2 * LEAD[k][1]), -LEAD[k][0]))
NAMES = {'S1': 'a^2 Box^2', 'S2': 'H^2 a^2 Box', 'S3': 'H^4 a^2', 'S4': 'H^2 Lap', 'S5': 'H a d0 Box',
         'S6': 'H^3 a d0', 'S7': 'Lap Box', 'S8': 'a^-2 Lap^2', 'S9': 'H a^-1 Lap d0',
         'Q1': 'a d0 Box^2/H', 'Q2': 'a^-1 Lap d0 Box/H', 'Q3': 'a^-3 Lap^2 d0/H',
         'R1': 'a^2 Box^3/H^2', 'R2': 'Lap Box^2/H^2', 'R3': 'a^-2 Lap^2 Box/H^2', 'R4': 'a^-4 Lap^3/H^2'}
TEX = {'S1': r'a^2\square^2', 'S2': r'H^2a^2\square', 'S3': r'H^4a^2', 'S4': r'H^2\nabla^2',
       'S5': r'Ha\partial_0\square', 'S6': r'H^3a\partial_0', 'S7': r'\nabla^2\square', 'S8': r'a^{-2}\nabla^4',
       'S9': r'Ha^{-1}\nabla^2\partial_0', 'Q1': r'a\partial_0\square^2/H', 'Q2': r'a^{-1}\nabla^2\partial_0\square/H',
       'Q3': r'a^{-3}\nabla^4\partial_0/H', 'R1': r'a^2\square^3/H^2', 'R2': r'\nabla^2\square^2/H^2',
       'R3': r'a^{-2}\nabla^4\square/H^2', 'R4': r'a^{-4}\nabla^6/H^2'}


def _scalar(afun, n):
    """coefficient of a^(2-n) H^(4-n) in afun (asserts that afun is a single such power)."""
    afun = afun.simplify()
    if not afun.t:
        return sp.Integer(0)
    if len(afun.t) != 1:
        raise ValueError('coefficient is not a single power of a: %s' % afun.t)
    (s, c), = afun.t.items()
    if sp.expand(s - (2 - n)) != 0:
        raise ValueError('wrong power of a: a^%s for n = %s' % (s, n))
    v = sp.simplify(c / H**(4 - n))
    if v.has(H):
        raise ValueError('wrong power of H: %s' % c)
    return sp.factor(v)


def decompose(op):
    """exact decomposition of a local operator on the 16 structures; returns {name: coefficient}."""
    rem = Op(op.t).simplify()
    out = {}
    for name in ORDER:
        i, j = LEAD[name]
        n = i + 2 * j
        c = _scalar(rem.t.get((i, j), AFun()), n)
        lead = _scalar(STRUCT[name].t[(i, j)], n)
        coef = sp.factor(sp.simplify(c / lead)) if c != 0 else sp.Integer(0)
        out[name] = coef
        if coef != 0:
            rem = (rem + STRUCT[name].scale(-coef)).simplify()
    if rem.t:
        raise ValueError('nonzero remainder after decomposition: %s' % {k: v.t for k, v in rem.t.items()})
    return out


# ----------------------------------------------------------------------------------------------------------
# Local parts of the integer powers of 1/y, in units of N delta^D/a^D, as polynomials in B = Box/H^2
#   (145): (1/y)^(D-2) -> 16(D-2)
#   (146): (1/y)^(D-1) -> 8/(D-2) B - 8
#   (147): (1/y)^D     -> 4/((D-2)(D-1)D) B^2 - 4/((D-1)D) B
#   (1/y)^(D+1) = [B + D](1/y)^D / (2D(D+2))   (exact: Bop y^-D = 2D(D+2) y^(-D-1) - D y^-D; no propagator power)
# keys: k with power (1/y)^(D-k): 2, 1, 0, -1;  value {m: coefficient of B^m}
# ----------------------------------------------------------------------------------------------------------
def local_parts():
    L2 = {0: 16 * (D - 2)}
    L1 = {1: 8 / (D - 2), 0: sp.Integer(-8)}
    L0 = {2: 4 / ((D - 2) * (D - 1) * D), 1: -4 / ((D - 1) * D)}
    Lm1 = {}
    for m, c in L0.items():          # [B + D] L0 / (2D(D+2))
        Lm1[m + 1] = Lm1.get(m + 1, 0) + c / (2 * D * (D + 2))
        Lm1[m] = Lm1.get(m, 0) + D * c / (2 * D * (D + 2))
    return {2: L2, 1: L1, 0: L0, -1: {m: sp.factor(v) for m, v in Lm1.items()}}


LOCAL = local_parts()
RHO = 4 / (D - 2)**2     # (K N)/U_T, K = H^(2D-4) pi^-D Gamma(D/2-1)^2, U_T = i H^(D-4) Gamma(D/2)/((4pi)^(D/2)(D-4)(D-3))

# ----------------------------------------------------------------------------------------------------------
# External operators (90)-(100): (Dop, [(c, p, r)]) with Dop acting on x and a^p a'^r prefactors
# ----------------------------------------------------------------------------------------------------------
h = D / 2
OPERATORS = {
    'alpha':  ('Box2',   [(1, h + 1, h + 1)]),
    'beta1':  ('H2Box',  [(1, h + 1, h + 1)]),
    'beta2':  ('H2Box',  [(1, h + 2, h), (1, h, h + 2)]),
    'gamma1': ('H4',     [(1, h + 1, h + 1)]),
    'gamma2': ('H4',     [(1, h + 2, h), (1, h, h + 2)]),
    'gamma3': ('H4',     [(1, h + 2, h), (2, h + 1, h + 1), (1, h, h + 2)]),
    'delta':  ('LapBox', [(1, h + 1, h - 1), (1, h - 1, h + 1)]),
    'eps1':   ('H2Lap',  [(1, h, h)]),
    'eps2':   ('H2Lap',  [(1, h + 1, h - 1), (1, h - 1, h + 1)]),
    'eps3':   ('H2Lap',  [(1, h + 1, h - 1), (2, h, h), (1, h - 1, h + 1)]),
    'zeta':   ('Lap2',   [(1, h - 1, h - 1)]),
}
DOPS = {'Box2': BOX @ BOX, 'H2Box': BOX.scale(H**2), 'H4': ONE.scale(H**4), 'LapBox': LAP @ BOX,
        'H2Lap': LAP.scale(H**2), 'Lap2': LAP @ LAP}
OPNAMES = list(OPERATORS)


def localized_operator(X, Pm):
    """normal-ordered operator of X acting on sum_m Pm[m] B^m (delta/a^D) (kernel rule; unit U_T)."""
    dop, terms = OPERATORS[X]
    tot = Op()
    Bop = BOX.scale(1 / H**2)
    inner = Op()
    for m, c in Pm.items():
        if c != 0:
            inner = inner + power(Bop, m).scale(c)
    for c, p, r in terms:
        piece = mul(apow(p, c)) @ DOPS[dop] @ inner @ mul(apow(r - D))
        tot = tot + piece
    return tot.simplify()


def P_of_totals(coeffs):
    """coeffs = {k: c_k} for f_X > U sum_k c_k (1/y)^(D-k), k in {2, 1, 0, -1};  returns {m: P_m} with
    f_X|loc = U_T sum_m P_m B^m (delta/a^D)."""
    Pm = {}
    for k, c in coeffs.items():
        if c == 0:
            continue
        for m, l in LOCAL[k].items():
            Pm[m] = Pm.get(m, 0) + RHO * c * l
    return {m: sp.factor(sp.simplify(v)) for m, v in Pm.items() if sp.simplify(v) != 0}


def row(X, coeffs):
    """decomposed local row of X f_X (unit U_T)."""
    Pm = P_of_totals(coeffs)
    if not Pm:
        return {k: sp.Integer(0) for k in ORDER}
    return decompose(localized_operator(X, Pm))


def symmetry_residuals(t):
    """x <-> x' symmetry of a local kernel (T10-5 row test):  S5 = 2(D-2) S1, S6 = (D-2)[S2 - (D-2) S1], S9 = D S7,
    and no S8, Q, R terms."""
    g = lambda k: t.get(k, 0)
    return {'S5-2(D-2)S1': sp.factor(sp.simplify(g('S5') - 2 * (D - 2) * g('S1'))),
            'S6-(D-2)[S2-(D-2)S1]': sp.factor(sp.simplify(g('S6') - (D - 2) * (g('S2') - (D - 2) * g('S1')))),
            'S9-D S7': sp.factor(sp.simplify(g('S9') - D * g('S7'))),
            'S8': sp.factor(g('S8')),
            'Q,R': [sp.factor(g(k)) for k in ('Q1', 'Q2', 'Q3', 'R1', 'R2', 'R3', 'R4')]}


if __name__ == '__main__':
    # self-test: the S-basis relations of T10 (V[P1], V[P2]) and (148)-(149)
    n = sp.Symbol('n')
    print('order of the triangular decomposition:', ORDER)
    for name in ORDER:
        dec = decompose(STRUCT[name])
        bad = {k: v for k, v in dec.items() if sp.simplify(v - (1 if k == name else 0)) != 0}
        print('  %-3s %-22s %s' % (name, NAMES[name], 'OK' if not bad else 'FAIL %s' % bad))
    for nn in (sp.Rational(-3, 2), sp.Rational(1, 3)):
        op = mul(apow(2 - nn)) @ BOX @ BOX @ mul(apow(nn))
        dec = decompose(op)
        ref = {'S1': 1, 'S2': -2 * nn * (3 * nn + D - 1), 'S5': -4 * nn, 'S6': 4 * nn**3, 'S4': 4 * nn * (nn - 1),
               'S3': nn**2 * (nn + D - 1)**2}
        ok = all(sp.simplify(dec.get(k, 0) - ref.get(k, 0)) == 0 for k in ORDER)
        print('  (149) with n = %s: %s' % (nn, 'OK' if ok else 'FAIL %s' % dec))
