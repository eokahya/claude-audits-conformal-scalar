"""
g08lib.py -- engine for global test G08 (the ln(aa') sector), written for G08.

It shares no code with the T03, T13-T15, T18, T19, T23, G03-G05 scripts.

Idea (derived here, see notes/chapters/G08.tex, Sec. "Method").
  The graviton propagator enters every one-loop diagram linearly.  Its de Sitter
  breaking part is
        <h_{mu nu}(x) h_{rho sigma}(x')>_ln = k [T^A]_{mu nu rho sigma} [u(eta) + u(eta')] ,
  u = ln a, k = H^{D-2} Gamma(D-1)/((4 pi)^{D/2} Gamma(D/2)),
  [T^A] = 2 etabar_{mu(rho} etabar_{sigma)nu} - 2/(D-3) etabar_{mu nu} etabar_{rho sigma}  (B (42)).
  T^A is purely spatial and u depends on time only, so in this sector the graviton
  field is effectively h_ij(eta): a spatially homogeneous, purely spatial metric
  perturbation  g~ = diag(-1, delta + kappa h(eta)).  The correlator is reproduced by
  the formal decomposition h = A + B u(eta) with constant symmetric matrices A, B and
        <A (x) B> = <B (x) A> = k T^A ,   <A A> = <B B> = 0 .
  (Check: <h(x)h(x')> = <AB>u(eta') + <BA>u(eta) = kT(u+u'); coincident values and
  derivatives, e.g. <h d0^2 h> = k T u'', <d0h d0h> = 0, follow automatically.)
  Hence the complete ln-sector self-mass is the A-B bilinear part of
        -iM^2[h] = i V2[h] + (i V1[h]) G (i V1[h])      (definition B (13) = A (13)),
  contracted with k T^A, where V1, V2 are the O(kappa), O(kappa^2) parts of the
  rescaled-frame scalar operator K[h] = d_mu(sqrt(-g~) g~^{mu nu} d_nu) - xi sqrt(-g~) R~,
  G = i Delta_cf is the flat massless propagator (d^2 G = i delta^D) and xi = (D-2)/(4(D-1)).

  The graviton carries no spatial momentum here, so the computation is done in the
  mixed representation (eta, eta'; p): d_i -> i p_i on functions of x - x',
        G~(eta - eta'; p) = exp(-i p |eta - eta'|)/(2p)   (exact in every D),
        (d_eta^2 + p^2) G~ = -i delta(eta - eta').
  D enters only through xi and through the T^A contractions.

Kernel objects: dict {(kind, m): coefficient}; kind 'G' means coef(eta,eta',p) d_eta^m G~,
kind 'd' means coef(eta,eta',p) d_eta^m delta(eta-eta') (d_eta = derivative w.r.t. the first
argument), kind 'L' (after localize) means f(eta,p) d_eta^m delta(eta-eta') with f independent
of eta' ("left" convention: acting on g(eta') it gives f(eta) g^{(m)}(eta)).

Canonical form (unique, see notes): normal part with m in {0,1} on G~ only, plus 'L' terms.
"""
import sympy as sp

eta, etap = sp.symbols('eta etap', negative=True)
H, p, kap = sp.symbols('H p kappa', positive=True)
D = sp.Symbol('D')
I = sp.I
u = sp.Function('u')

# A/B invariant symbols.  tA = tr A, pA = p.A.p, tAB = tr(AB), pAB = p.A.B.p, ...
tA, tB, pA, pB = sp.symbols('tA tB pA pB')
tAA, tAB, tBB, pAA, pAB, pBB = sp.symbols('tAA tAB tBB pAA pAB pBB')
AB_SYMS = [tA, tB, pA, pB, tAA, tAB, tBB, pAA, pAB, pBB]

xi = (D - 2) / (4 * (D - 1))


# ---------------------------------------------------------------- contraction data
def contraction_values(Dv=D):
    """<A_ij B_kl> = T_ijkl (per unit k): values of the six bilinear invariants.
    Closed forms; verified by explicit components in check_G08_vertex.py."""
    return {
        'tt': -4 * (Dv - 1) / (Dv - 3),                  # trA trB
        'tp': -4 / (Dv - 3),                             # trA pBp / p^2  (= pAp trB / p^2)
        'pp': 2 * (Dv - 4) / (Dv - 3),                   # pAp pBp / p^4
        'tr': (Dv - 1) * (Dv**2 - 3 * Dv - 2) / (Dv - 3),  # tr(AB)
        'pq': (Dv**2 - 3 * Dv - 2) / (Dv - 3),           # pABp / p^2
    }


def contract(expr, Dv=D):
    """Keep the A-B bilinear part of a polynomial in the invariant symbols and
    replace it by its T^A contraction (per unit k)."""
    cv = contraction_values(Dv)
    expr = sp.expand(expr)
    poly = sp.Poly(expr, *AB_SYMS)
    out = 0
    for mon, c in poly.terms():
        e = dict(zip(AB_SYMS, mon))
        if sum(mon) == 2 and e[tA] == 1 and e[tB] == 1:
            out += c * cv['tt']
        elif sum(mon) == 2 and e[tA] == 1 and e[pB] == 1:
            out += c * cv['tp'] * p**2
        elif sum(mon) == 2 and e[pA] == 1 and e[tB] == 1:
            out += c * cv['tp'] * p**2
        elif sum(mon) == 2 and e[pA] == 1 and e[pB] == 1:
            out += c * cv['pp'] * p**4
        elif sum(mon) == 1 and e[tAB] == 1:
            out += c * cv['tr']
        elif sum(mon) == 1 and e[pAB] == 1:
            out += c * cv['pq'] * p**2
        # everything else (AA, BB, single A or B, constants) has zero expectation value
    return out


# ---------------------------------------------------------------- vertices
def h_invariants(var):
    """Trace invariants of h = A + B u(var) and of its time derivatives."""
    U = u(var)
    U1, U2 = sp.diff(U, var), sp.diff(U, var, 2)
    return dict(
        t=tA + tB * U,
        t2=tAA + 2 * tAB * U + tBB * U**2,        # tr h^2
        php=pA + pB * U,
        ph2p=pAA + 2 * pAB * U + pBB * U**2,      # p.h^2.p
        thdd=(tAB + tBB * U) * U2,                # tr(h h'')
        thd2=tBB * U1**2,                         # tr(h'^2)
        td=tB * U1, tdd=tB * U2,
    )


def vertex_coefficients(var, order, xiv=None):
    """K[h] = d_eta(g00 d_eta) - gij p_i p_j - xi sqrt(g) R  (mixed representation),
    with  g00 = -sqrt(gamma),  gij = sqrt(gamma) gamma^{ij},
    sqrt(gamma) = 1 + kappa t/2 + kappa^2 (t^2/8 - t2/4),
    sqrt(gamma) gamma^{ij} = delta + kappa(t/2 delta - h) + kappa^2(h^2 - t h/2 + (t^2/8 - t2/4) delta)
    (B (14) restricted to h_ij(eta); checked against exact matrix series in check_G08_vertex.py),
    sqrt(g) R = kappa t'' + kappa^2(-tr(h h'') - 3/4 tr(h'^2) + 1/4 t'^2 + 1/2 t t'')
    (B (15) restricted to h_ij(eta); checked against an exact curvature computation).
    Returns (f, c) with V_order = d_eta f d_eta + c."""
    if xiv is None:
        xiv = xi
    q = h_invariants(var)
    t, t2, php, ph2p = q['t'], q['t2'], q['php'], q['ph2p']
    if order == 1:
        f = -kap * t / 2
        c = -kap * (t * p**2 / 2 - php) - xiv * kap * q['tdd']
    elif order == 2:
        s2 = t**2 / 8 - t2 / 4
        f = -kap**2 * s2
        c = (-kap**2 * (ph2p - t * php / 2 + s2 * p**2)
             - xiv * kap**2 * (-q['thdd'] - sp.Rational(3, 4) * q['thd2']
                              + sp.Rational(1, 4) * q['td']**2 + q['t'] * q['tdd'] / 2))
    else:
        raise ValueError
    return sp.expand(f), sp.expand(c)


# ---------------------------------------------------------------- kernel calculus
def kadd(K, key, c):
    K[key] = K.get(key, 0) + c


def d_eta(K):
    out = {}
    for (kind, m), c in K.items():
        kadd(out, (kind, m), sp.diff(c, eta))
        kadd(out, (kind, m + 1), c)
    return out


def d_etap(K):
    out = {}
    for (kind, m), c in K.items():
        kadd(out, (kind, m), sp.diff(c, etap))
        kadd(out, (kind, m + 1), -c)     # the objects depend on eta - eta'
    return out


def kmul(K, f):
    return {key: c * f for key, c in K.items()}


def ksum(*Ks):
    out = {}
    for K in Ks:
        for key, c in K.items():
            kadd(out, key, c)
    return out


def apply_op(K, f, c, side):
    """Apply d f d + c on the eta side ('x') or on the eta' side ('xp')."""
    d = d_eta if side == 'x' else d_etap
    return ksum(d(kmul(d(K), f)), kmul(K, c))


def reduce_G(K):
    """d^m G~ with m >= 2  ->  -p^2 d^{m-2} G~ - i d^{m-2} delta."""
    K = dict(K)
    while True:
        hi = [key for key in K if key[0] == 'G' and key[1] >= 2]
        if not hi:
            return K
        for key in hi:
            c = K.pop(key)
            kadd(K, ('G', key[1] - 2), -p**2 * c)
            kadd(K, ('d', key[1] - 2), -I * c)


def localize(K):
    """c(eta,eta') d_eta^m delta(eta-eta') = sum_j binom(m,j) [d_eta'^j c](eta,eta) d_eta^{m-j} delta."""
    out = {}
    for (kind, m), c in K.items():
        if kind == 'G':
            kadd(out, (kind, m), c)
            continue
        # 'd' and 'L' are treated alike ('L' may have acquired eta' dependence from an x' operator)
        for j in range(m + 1):
            cj = sp.diff(c, etap, j).subs(etap, eta)
            kadd(out, ('L', m - j), sp.binomial(m, j) * cj)
    return out


def canonical(K):
    K = localize(reduce_G(K))
    return {key: sp.expand(c) for key, c in K.items() if sp.expand(c) != 0}


def kcontract(K, Dv=D):
    return {key: sp.expand(contract(c, Dv)) for key, c in K.items()}


def kclean(K):
    out = {}
    for key, c in K.items():
        c = sp.factor(sp.simplify(c))
        if c != 0:
            out[key] = c
    return out


def kdiff(K1, K2):
    keys = set(K1) | set(K2)
    return {key: sp.cancel(sp.expand(K1.get(key, 0) - K2.get(key, 0))) for key in keys}


def is_zero(K):
    return all(sp.cancel(sp.expand(c)) == 0 for c in K.values())


# ---------------------------------------------------------------- the diagrams
XI = sp.Symbol('XI')   # bookkeeping symbol for xi: power 0 kinetic, 1 conformal-kinetic, 2 CC-CC


def four_point(xiv=None):
    """i V2[h] as a local kernel (A-B bilinear part kept later)."""
    f2, c2 = vertex_coefficients(eta, 2, xiv)
    K = apply_op({('d', 0): sp.Integer(1)}, f2, c2, 'x')
    return {key: I * c for key, c in K.items()}


def three_point(xiv=None):
    """(i V1)(G)(i V1) = -V1_x V1_x' G~ (A-B bilinear part kept later)."""
    f1, c1 = vertex_coefficients(eta, 1, xiv)
    f1p, c1p = vertex_coefficients(etap, 1, xiv)
    K = {('G', 0): sp.Integer(1)}
    K = apply_op(K, f1p, c1p, 'xp')
    K = apply_op(K, f1, c1, 'x')
    return {key: -c for key, c in K.items()}


def split_by_xi(K):
    """Split a kernel computed with xiv=XI into its XI^0, XI^1, XI^2 parts (XI -> xi restored)."""
    out = {0: {}, 1: {}, 2: {}}
    for key, c in K.items():
        pc = sp.Poly(sp.expand(c), XI)
        for (n,), cn in pc.terms():
            kadd(out[n], key, cn * xi**n)
    return out


# ---------------------------------------------------------------- dS specialization
a_x = -1 / (H * eta)
a_xp = -1 / (H * etap)


def to_dS(expr):
    """u -> ln a (u' = H a, u'' = H^2 a^2, ...).  ln a and ln a' are kept as symbols lx, lxp."""
    lx, lxp = sp.symbols('lx lxp')
    e = expr
    for var, lsym in ((eta, lx), (etap, lxp)):
        a = -1 / (H * var)
        for n in range(6, 0, -1):
            e = e.subs(sp.Derivative(u(var), (var, n)), sp.diff(sp.log(a), var, n))
        e = e.subs(u(var), lsym)
    return sp.expand(e)


def kdS(K):
    return {key: sp.cancel(to_dS(c)) for key, c in K.items()}
