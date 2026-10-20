"""g07_abstract.py -- helper module for global test G07: abstract tensor algebra in symbolic dimension D.

Purpose
    Exact, dimension-general evaluation of the printed formal 3-point expressions
        A (26) = B (20)   (conformal-conformal, CC),
        B (22)            (kinetic-kinetic, KK),
        B (28)            (kinetic-conformal cross, both orderings 3K and K3),
    when the graviton two-point function is replaced by a Weyl-mode and/or pure-gauge two-point function, and of the
    Ward-identity prediction built from the Weyl / diffeomorphism field redefinition.

Representation
    * Every derivative is a formal commuting vector:
        q  : x-derivative acting on the scalar line S,     qp : x'-derivative acting on S,
        r  : x-derivative acting on the scalar function f of the graviton two-point function,
        rp : x'-derivative acting on f.
      An outer derivative that acts on a product (Leibniz rule) is the vector sum q + r (or qp + rp).
    * Constant vectors k, l, m, n carry the tensor structure of the gauge-parameter correlators
        <sigma(x) xi^d(x')> = k^d f_K,  <xi^b(x) sigma(x')> = l^b f_L,  <xi^b(x) xi^d(x')> = m^b n^d f_M  or  eta^{bd} f_E.
      By linearity these are fully general (any tensor-valued correlator is a sum of such products).
    * A term is coeff * prod V(name, index) * prod eta(index, index).  Every index that appears twice is contracted
      with the flat metric; eta^m_m = D.  After full contraction a term is a monomial in the inner products v.w,
      represented by sympy symbols 'v.w'.  An identity that holds as a polynomial identity in these symbols holds for
      every D and every choice of functions; a non-vanishing polynomial is confirmed to be nonzero at D = 4, 5 by the
      pointwise engine (check_G07_pointwise.py).

Graviton two-point function  X^{ab cd}(x;x') = <h^{ab}(x) h^{cd}(x')>  (first pair at x, as in A (20) = B (18)),
for h_{mn} = sigma eta_{mn} + d_m xi_n + d_n xi_m:
    WW: eta^{ab} eta^{cd} f_W
    K : eta^{ab} (d'^c k^d + d'^d k^c) f_K
    L : (d^a l^b + d^b l^a) eta^{cd} f_L
    M : d^a d'^c m^b n^d + d^a d'^d m^b n^c + d^b d'^c m^a n^d + d^b d'^d m^a n^c   (on f_M)
    E : the same with m^b n^d -> eta^{bd}                                           (on f_E)
The pure-gauge two-point function of the plan entry is channel E: d_(m d'_(r [eta_n)s) G] up to the factor 4.

No other file is imported.  Runtime: negligible (it is a library).
"""
import itertools
import sympy as sp

Dsym = sp.Symbol('D')

_counter = itertools.count(1)


def fresh(n=1):
    """n fresh index names."""
    names = ['i%d' % next(_counter) for _ in range(n)]
    return names if n > 1 else names[0]


class Expr:
    """A sum of terms; a term is (coeff, factors), factor = ('v', name, idx) or ('g', i, j)."""
    __slots__ = ('terms',)

    def __init__(self, terms=None):
        self.terms = list(terms) if terms else []

    def __add__(self, o):
        return Expr(self.terms + o.terms)

    def __sub__(self, o):
        return self + o.scale(-1)

    def __neg__(self):
        return self.scale(-1)

    def scale(self, c):
        c = sp.sympify(c)
        return Expr([(c * cc, f) for cc, f in self.terms])

    def __mul__(self, o):
        if isinstance(o, Expr):
            return Expr([(c1 * c2, f1 + f2) for c1, f1 in self.terms for c2, f2 in o.terms])
        return self.scale(o)

    def __rmul__(self, o):
        return self.scale(o)


ZERO = Expr([])
ONE = Expr([(sp.Integer(1), tuple())])


def V(name, idx):
    return Expr([(sp.Integer(1), (('v', name, idx),))])


def g(i, j):
    return Expr([(sp.Integer(1), (('g', i, j),))])


def dot(a, b):
    a, b = sorted((a, b))
    return sp.Symbol('%s.%s' % (a, b))


def contract_term(coeff, factors, Dval=Dsym):
    """Fully contract one term; every index must occur exactly twice. Returns a sympy expression."""
    vecs = [[f[1], f[2]] for f in factors if f[0] == 'v']
    mets = [[f[1], f[2]] for f in factors if f[0] == 'g']
    c = coeff
    while mets:
        p, q = mets.pop()
        if p == q:
            c = c * Dval
            continue
        done = False
        for v in vecs:
            if v[1] == q:
                v[1] = p
                done = True
                break
        if not done:
            for mm in mets:
                if mm[0] == q:
                    mm[0] = p
                    done = True
                    break
                if mm[1] == q:
                    mm[1] = p
                    done = True
                    break
        if not done:
            raise ValueError('free index %s in term %s' % (q, factors))
    pairs = {}
    for name, idx in vecs:
        pairs.setdefault(idx, []).append(name)
    mono = sp.Integer(1)
    for idx, names in pairs.items():
        if len(names) != 2:
            raise ValueError('index %s occurs %d times' % (idx, len(names)))
        mono *= dot(names[0], names[1])
    return c * mono


def evaluate(e, Dval=Dsym):
    return sp.expand(sum((contract_term(c, f, Dval) for c, f in e.terms), sp.Integer(0)))


# ------------------------------------------------------------------ derivative vectors
def Ox(i):     # outer x-derivative: acts on S and on the graviton function
    return V('q', i) + V('r', i)


def Oxp(i):    # outer x'-derivative
    return V('qp', i) + V('rp', i)


def Sx(i):     # inner x-derivative on S only
    return V('q', i)


def Sxp(i):
    return V('qp', i)


def Gx(i):     # x-derivative on the graviton two-point function only
    return V('r', i)


def Gxp(i):
    return V('rp', i)


CHANNELS = ('WW', 'K', 'L', 'M', 'E')


def X(a, b, c, d, ch):
    """<h^{ab}(x) h^{cd}(x')> for the channel ch (first pair at x)."""
    if ch == 'WW':
        return g(a, b) * g(c, d)
    if ch == 'K':
        return g(a, b) * (V('rp', c) * V('k', d) + V('rp', d) * V('k', c))
    if ch == 'L':
        return (V('r', a) * V('l', b) + V('r', b) * V('l', a)) * g(c, d)
    if ch == 'M':
        return (V('r', a) * V('rp', c) * V('m', b) * V('n', d) + V('r', a) * V('rp', d) * V('m', b) * V('n', c)
                + V('r', b) * V('rp', c) * V('m', a) * V('n', d) + V('r', b) * V('rp', d) * V('m', a) * V('n', c))
    if ch == 'E':
        return (V('r', a) * V('rp', c) * g(b, d) + V('r', a) * V('rp', d) * g(b, c)
                + V('r', b) * V('rp', c) * g(a, d) + V('r', b) * V('rp', d) * g(a, c))
    raise ValueError(ch)


# ------------------------------------------------------------------ the printed formal expressions (bracket terms)
def CC_terms(ch, reading='contraction'):
    """A (26) = B (20) bracket, multiplied by S (undifferentiated); 4 terms with printed signs (+,-,-,+) stripped.
    reading='contraction': each index pair belongs to the point of the derivatives it is contracted with
                            (= the T04-3 corrected placement  d_m d_n d'^2 i[^{mn} D^b_b]);
    reading='eq18'       : first pair at x as in A (20)/B (18) (printed  d_m d_n d'^2 i[^a_a D^{mn}])."""
    i, j, a, b = fresh(4)
    t1 = Gx(i) * Gx(i) * Gxp(j) * Gxp(j) * X(a, a, b, b, ch)
    m, n, j2, b2 = fresh(4)
    if reading == 'contraction':
        t2 = Gx(m) * Gx(n) * Gxp(j2) * Gxp(j2) * X(m, n, b2, b2, ch)
    else:
        t2 = Gx(m) * Gx(n) * Gxp(j2) * Gxp(j2) * X(b2, b2, m, n, ch)
    m3, n3, i3, a3 = fresh(4)
    t3 = Gxp(m3) * Gxp(n3) * Gx(i3) * Gx(i3) * X(a3, a3, m3, n3, ch)
    m4, n4, a4, b4 = fresh(4)
    t4 = Gx(m4) * Gx(n4) * Gxp(a4) * Gxp(b4) * X(m4, n4, a4, b4, ch)
    return [t1, t2, t3, t4], [1, -1, -1, 1]


def KK_terms(ch):
    """B (22) bracket: 4 terms, printed coefficients (1/2, -1, -1/4, 1/2)."""
    al, be, nu, rho = fresh(4)
    t1 = Ox(al) * Oxp(nu) * X(al, be, rho, rho, ch) * Sx(be) * Sxp(nu)
    al, be, rho, sig = fresh(4)
    t2 = Ox(al) * Oxp(rho) * X(al, be, rho, sig, ch) * Sx(be) * Sxp(sig)
    mu, nu, al, rho = fresh(4)
    t3 = Ox(mu) * Oxp(nu) * X(al, al, rho, rho, ch) * Sx(mu) * Sxp(nu)
    mu, rho, sig, al = fresh(4)
    t4 = Ox(mu) * Oxp(rho) * X(al, al, rho, sig, ch) * Sx(mu) * Sxp(sig)
    return [t1, t2, t3, t4], [sp.Rational(1, 2), -1, -sp.Rational(1, 4), sp.Rational(1, 2)]


def X3K_terms(ch, reading='contraction'):
    """First half (first two lines) of the B (28) bracket: conformal vertex at x, kinetic at x'.
    Printed coefficients (2, -1, -2, 1).  reading='eq18' takes the printed slots literally with the first pair at x
    (i[^{mn} D^g_g], i[^{mn} D^{rs}], i[^a_a D^{rs}]); 'contraction' is the T18-4 placement."""
    mu, nu, rho, ga = fresh(4)
    if reading == 'contraction':
        t1 = Oxp(mu) * Sxp(nu) * Gx(rho) * Gx(rho) * X(ga, ga, mu, nu, ch)
    else:
        t1 = Oxp(mu) * Sxp(nu) * Gx(rho) * Gx(rho) * X(mu, nu, ga, ga, ch)
    mu, rho, al, ga = fresh(4)
    t2 = Oxp(mu) * Sxp(mu) * Gx(rho) * Gx(rho) * X(al, al, ga, ga, ch)
    mu, nu, rho, sig = fresh(4)
    if reading == 'contraction':
        t3 = Oxp(mu) * Sxp(nu) * Gx(rho) * Gx(sig) * X(rho, sig, mu, nu, ch)
    else:
        t3 = Oxp(mu) * Sxp(nu) * Gx(rho) * Gx(sig) * X(mu, nu, rho, sig, ch)
    mu, rho, sig, ga = fresh(4)
    if reading == 'contraction':
        t4 = Oxp(mu) * Sxp(mu) * Gx(rho) * Gx(sig) * X(rho, sig, ga, ga, ch)
    else:
        t4 = Oxp(mu) * Sxp(mu) * Gx(rho) * Gx(sig) * X(ga, ga, rho, sig, ch)
    return [t1, t2, t3, t4], [2, -1, -2, 1]


def XK3_terms(ch):
    """Second half (last two lines) of the B (28) bracket: kinetic vertex at x, conformal at x' (slots as printed,
    which agree with A (20)/B (18))."""
    mu, nu, rho, ga = fresh(4)
    t1 = Ox(mu) * Sx(nu) * Gxp(rho) * Gxp(rho) * X(mu, nu, ga, ga, ch)
    mu, rho, al, ga = fresh(4)
    t2 = Ox(mu) * Sx(mu) * Gxp(rho) * Gxp(rho) * X(al, al, ga, ga, ch)
    mu, nu, rho, sig = fresh(4)
    t3 = Ox(mu) * Sx(nu) * Gxp(rho) * Gxp(sig) * X(mu, nu, rho, sig, ch)
    mu, rho, sig, al = fresh(4)
    t4 = Ox(mu) * Sx(mu) * Gxp(rho) * Gxp(sig) * X(al, al, rho, sig, ch)
    return [t1, t2, t3, t4], [2, -1, -2, 1]


# ------------------------------------------------------------------ Ward-identity prediction
def a_weyl(Dv=Dsym):
    """Weyl weight: delta phi~ = kappa a sigma phi~ with a = (D-2)/4, i.e. c = a kappa."""
    return (Dv - 2) / sp.Integer(4)


def _vert_sigma(primed, a):
    i = fresh()
    if primed:
        return (Oxp(i) * Oxp(i) + Sxp(i) * Sxp(i)).scale(a)
    return (Ox(i) * Ox(i) + Sx(i) * Sx(i)).scale(a)


def _vert_xi(b, primed):
    i = fresh()
    if primed:
        return -(Oxp(i) * Oxp(i) * Sxp(b)) + Oxp(b) * Sxp(i) * Sxp(i)
    return -(Ox(i) * Ox(i) * Sx(b)) + Ox(b) * Sx(i) * Sx(i)


def prediction(ch, Dv=Dsym):
    """-<(d^2 Phi + Psi)(x) (d^2 Phi + Psi)(x')>, with Phi = (a sigma - xi.d) phi~, Psi = a sigma d^2 phi~ + d_n(xi^n d^2 phi~),
    i.e. the self-mass of the vertex  int d^2 phi~ * delta phi~,  delta phi~ = kappa (a sigma - xi.d) phi~  (kappa = 1).
    Off shell (S arbitrary)."""
    a = a_weyl(Dv)
    if ch == 'WW':
        return -(_vert_sigma(False, a) * _vert_sigma(True, a))
    if ch == 'K':
        d = fresh()
        return -(_vert_sigma(False, a) * _vert_xi(d, True) * V('k', d))
    if ch == 'L':
        b = fresh()
        return -(_vert_xi(b, False) * _vert_sigma(True, a) * V('l', b))
    if ch == 'M':
        b, d = fresh(2)
        return -(_vert_xi(b, False) * _vert_xi(d, True) * V('m', b) * V('n', d))
    if ch == 'E':
        b, d = fresh(2)
        return -(_vert_xi(b, False) * _vert_xi(d, True) * g(b, d))
    raise ValueError(ch)


def onshell(poly):
    """Impose d^2 S = d'^2 S = 0 (x != x'): q.q = qp.qp = 0."""
    return sp.expand(poly.subs({dot('q', 'q'): 0, dot('qp', 'qp'): 0}))


def kt_of(Dv=Dsym):
    """kappa~ / kappa = (D-2)/(8(D-1))."""
    return (Dv - 2) / (8 * (Dv - 1))


def part_polys(ch, reading='contraction', Dv=Dsym):
    """The four parts as polynomials in the inner products, each with its PRINTED internal coefficients and WITHOUT
    the overall prefactor: CC bracket * S, 3K half, K3 half, KK bracket."""
    out = {}
    for name, (terms, coefs) in (('CC', CC_terms(ch, reading)), ('3K', X3K_terms(ch, reading)),
                                 ('K3', XK3_terms(ch)), ('KK', KK_terms(ch))):
        out[name] = sp.expand(sum((sp.sympify(cf) * evaluate(t, Dv) for t, cf in zip(terms, coefs)), sp.Integer(0)))
    return out


def term_polys(ch, reading='contraction', Dv=Dsym):
    """All 16 individual bracket terms (no coefficients), keyed ('CC',1..4), ('3K',1..4), ('K3',1..4), ('KK',1..4)."""
    out = {}
    for name, (terms, coefs) in (('CC', CC_terms(ch, reading)), ('3K', X3K_terms(ch, reading)),
                                 ('K3', XK3_terms(ch)), ('KK', KK_terms(ch))):
        for j, t in enumerate(terms):
            out[(name, j + 1)] = evaluate(t, Dv)
    return out


PRINTED_COEFS = {('CC', 1): 1, ('CC', 2): -1, ('CC', 3): -1, ('CC', 4): 1,
                 ('3K', 1): 2, ('3K', 2): -1, ('3K', 3): -2, ('3K', 4): 1,
                 ('K3', 1): 2, ('K3', 2): -1, ('K3', 3): -2, ('K3', 4): 1,
                 ('KK', 1): sp.Rational(1, 2), ('KK', 2): -1, ('KK', 3): -sp.Rational(1, 4), ('KK', 4): sp.Rational(1, 2)}


def prefactors(which, Dv=Dsym):
    """Overall prefactors (kappa = 1) of the parts CC, 3K, K3, KK."""
    kt = kt_of(Dv)
    if which == 'ledger':      # T04-1 (-4 kt^2), T18-1 (kappa kt), T14 (kappa^2)
        return {'CC': -4 * kt**2, '3K': kt, 'K3': kt, 'KK': sp.Integer(1)}
    if which == 'printed':     # A (26) = B (20): -kt^2 ; B (28): kt^2 ; B (22): kappa^2
        return {'CC': -kt**2, '3K': kt**2, 'K3': kt**2, 'KK': sp.Integer(1)}
    raise ValueError(which)
