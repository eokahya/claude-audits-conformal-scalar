"""
verify_algebraic.py -- T06 (verifier): independent EXACT check of Paper A Table VI by a
coordinate-free route.

Equations checked
    Paper A Table VI (all eleven rows, as printed and with the candidate corrections)
    against its definition F(y) d0^2 d0'^2 A(y), with the operators of Paper A
    (80)-(90); by-product: KW07 (I.93) for Box f(y) (printed as a sanity line).

Purpose
    Second, independent test of the identity
        F(y) d0^2 d0'^2 A(y) = sum_X X[f_X(y)]       (X = Paper A (80)-(90))
    for (i) the derived table of the notes (result box, transcribed from T06.tex),
    (ii) Paper A's printed Table VI (transcribed afresh from the 800-dpi rendering of
    p. 21), as printed and with the candidate corrections, and (iii) the exact form of
    the residuals.  Nothing is imported from the other T06 scripts.

Method (different from checklib.py / check_exact.py: no coordinates at all)
    Every quantity is a polynomial in a, b (= a'), y (coefficients in D, H) times
    derivatives P_k = phi^(k)(y) of a placeholder.  The derivation rules are derived
    directly from Paper A (33) with a = -1/(H eta), Delta eta = (a-b)/(H a b):
        d_eta  : a -> H a^2,  b -> 0,      y -> H [a (y-2) + 2 b]
        d_eta' : a -> 0,      b -> H b^2,  y -> H [b (y-2) + 2 a]
        Lap G(y) = H^2 [ 2(D-1) a b G' + 4 (a b y + (a-b)^2) G'' ]
            (radial Laplacian in D-1 dimensions; r^2 = y/(a b H^2) + Delta eta^2)
        Box = -a^-2 d_eta^2 - (D-2) H a^-1 d_eta + a^-2 Lap          (Paper A (62)).
    None of (I.84)-(I.93), (74) or (79) is used.  The engine is cross-checked against
    brute-force differentiation in explicit coordinates (D = 4, Cartesian) for the LHS
    and all eleven operators acting on a generic function.
    F = y^p, A = y^q with SYMBOLIC p, q and D; I^n with zero integration constants
    (I[y^s] = y^(s+1)/(s+1)).  Every table entry is a finite sum c_n y^(p+q+n); the
    residual divided by y^(p+q) is a Laurent polynomial in (a, b, y) with coefficients
    in Q(p, q, D, H), tested for exact vanishing.

Expected result
    engine cross-check: all True;  derived table: residual == 0;  printed table:
    residual == 0 only with BOTH corrections (beta1<->beta2, primes restored); the
    residual of 'primes only' equals c (beta1 - beta2)[I^4[F A'''']] with
    c = (D-2)(3D-4)/2; the residual of 'beta swap only' equals the missing-prime terms;
    printed(corrected) - derived = kernel element K[f], f = 4J1+(40y-16)J2+(28y^2-56y+48)J3;
    eps1 alternative reading 1/2 (D-2)^2 D fails.  Runtime ~1-2 min.
"""
import sympy as sp

a, b, y, D, H = sp.symbols('a b y D H')
p, q = sp.symbols('p q')
NPH = 14
Ph = sp.symbols('P0:%d' % NPH)          # P_k == phi^(k)(y)
R = sp.Rational


# ----------------------------------------------------------------------------- engine
def ddy(E):
    out = sp.diff(E, y)
    for k in range(NPH - 1):
        out += sp.diff(E, Ph[k]) * Ph[k + 1]
    return out


def d_eta(E):
    return sp.diff(E, a) * H * a**2 + ddy(E) * H * (a * (y - 2) + 2 * b)


def d_etap(E):
    return sp.diff(E, b) * H * b**2 + ddy(E) * H * (b * (y - 2) + 2 * a)


def lap(E):
    G1 = ddy(E)
    G2 = ddy(G1)
    return H**2 * (2 * (D - 1) * a * b * G1 + 4 * (a * b * y + (a - b)**2) * G2)


def box(E):
    return sp.expand(sp.cancel(-d_eta(d_eta(E)) / a**2 - (D - 2) * H * d_eta(E) / a + lap(E) / a**2))


m, n = a * b, a**2 + b**2
f0 = Ph[0]
OPS = ['alpha', 'beta1', 'beta2', 'gamma1', 'gamma2', 'gamma3', 'delta', 'eps1', 'eps2', 'eps3', 'zeta']
OPEXPR = {
    'alpha': m**2 * box(box(f0)), 'beta1': m**2 * H**2 * box(f0), 'beta2': m * n * H**2 * box(f0),
    'gamma1': m**2 * H**4 * f0, 'gamma2': m * n * H**4 * f0, 'gamma3': m * (a + b)**2 * H**4 * f0,
    'delta': n * lap(box(f0)), 'eps1': m * H**2 * lap(f0), 'eps2': n * H**2 * lap(f0),
    'eps3': (a + b)**2 * H**2 * lap(f0), 'zeta': lap(lap(f0))}
OPEXPR = {k: sp.expand(v) for k, v in OPEXPR.items()}
LHSEXPR = sp.expand(d_eta(d_eta(d_etap(d_etap(f0)))))          # times F(y), with A <-> phi


def coeffs(E):
    """E = sum_k C_k(a,b,y) P_k  ->  {k: C_k}"""
    out = {}
    for k in range(NPH):
        c = E.coeff(Ph[k])
        if c != 0:
            out[k] = sp.expand(c)
    assert sp.expand(E - sum(c * Ph[k] for k, c in out.items())) == 0
    return out


OPC = {k: coeffs(v) for k, v in OPEXPR.items()}
LHC = coeffs(LHSEXPR)


# ---------------------------------------------- engine cross-check against coordinates
def engine_crosscheck():
    t, tp = sp.symbols('t tp', negative=True)
    xs = sp.symbols('x1:4', real=True)            # D = 4: three spatial coordinates
    zs = [R(1, 3), -R(2, 7), R(1, 5)]
    a_, b_ = -1 / (H * t), -1 / (H * tp)
    r2 = sum((xi - zi)**2 for xi, zi in zip(xs, zs))
    yc = a_ * b_ * H**2 * (r2 - (t - tp)**2)
    lapc = lambda e: sum(sp.diff(e, xi, 2) for xi in xs)
    boxc = lambda e: -sp.diff(e, t, 2) / a_**2 - 2 * H / a_ * sp.diff(e, t) + lapc(e) / a_**2
    f = sp.Function('f')
    mc, nc = a_ * b_, a_**2 + b_**2
    OPc = {'alpha': lambda e: mc**2 * boxc(boxc(e)), 'beta1': lambda e: mc**2 * H**2 * boxc(e),
           'beta2': lambda e: mc * nc * H**2 * boxc(e), 'gamma1': lambda e: mc**2 * H**4 * e,
           'gamma2': lambda e: mc * nc * H**4 * e, 'gamma3': lambda e: mc * (a_ + b_)**2 * H**4 * e,
           'delta': lambda e: nc * lapc(boxc(e)), 'eps1': lambda e: mc * H**2 * lapc(e),
           'eps2': lambda e: nc * H**2 * lapc(e), 'eps3': lambda e: (a_ + b_)**2 * H**2 * lapc(e),
           'zeta': lambda e: lapc(lapc(e))}
    pt = {H: R(13, 10), t: -R(4, 7), tp: -R(11, 9), xs[0]: R(9, 5), xs[1]: R(-3, 4), xs[2]: R(7, 6)}
    yv = yc.subs(pt)
    assert yv > 0
    av, bv = a_.subs(pt), b_.subs(pt)
    fk = sp.symbols('fk0:9')

    def at_point(expr):
        expr = expr.doit()
        rep = {}
        for sub in expr.atoms(sp.Subs):
            k = sum(c for _, c in sub.args[0].variable_count)
            rep[sub] = fk[k]
        for der in expr.atoms(sp.Derivative):
            k = sum(c for _, c in der.variable_count)
            rep[der] = fk[k]
        expr = expr.xreplace(rep).subs(f(yc), fk[0])
        return sp.expand(expr.subs(pt))

    def engine_at(C):
        return sp.expand(sum(c.subs({a: av, b: bv, y: yv, D: 4, H: R(13, 10)}) * fk[k] for k, c in C.items()))

    res = {}
    for o in OPS:
        res[o] = sp.simplify(at_point(OPc[o](f(yc))) - engine_at(OPC[o])) == 0
    lhs_c = at_point(sp.diff(f(yc), t, 2, tp, 2))
    res['LHS d0^2 d0\'^2 A'] = sp.simplify(lhs_c - engine_at(LHC)) == 0
    return res


# ------------------------------------------------------------ functions: sums of y^(p+q+n)
S0 = p + q


class Fn(dict):
    """{n: c}  ==  sum_n c y^(p+q+n)"""

    def __add__(self, o):
        out = Fn(self)
        for k, v in o.items():
            out[k] = out.get(k, 0) + v
        return out

    def __neg__(self):
        return Fn({k: -v for k, v in self.items()})

    def __sub__(self, o):
        return self + (-o)

    def __rmul__(self, c):        # c: scalar (may depend on D) or a polynomial in y
        c = sp.expand(sp.sympify(c))
        out = Fn()
        for term in sp.Add.make_args(c):
            cc, yy = term.as_independent(y, as_Add=False)
            l = 0 if yy == 1 else sp.degree(yy, y)
            assert yy == y**l
            for k, v in self.items():
                out[k + l] = out.get(k + l, 0) + cc * v
        return out


def FA(i, j):
    """F^(i) A^(j) with F = y^p, A = y^q."""
    return Fn({-i - j: sp.ff(p, i) * sp.ff(q, j)})


def I(f, k=1):
    for _ in range(k):
        f = Fn({nn + 1: c / (S0 + nn + 1) for nn, c in f.items()})
    return f


def dk(f, k):
    for _ in range(k):
        f = Fn({nn - 1: c * (S0 + nn) for nn, c in f.items()})
    return f


Ivar = lambda k: I(FA(0, 4), k)                    # I^k[F A^(4)]
a1, a2, a3 = FA(1, 1), FA(1, 2), FA(1, 3)           # F'A', F'A'', F'A'''
J1 = I(a1) + I(a2, 2) + I(a3, 3)
J2 = I(a2) + I(a3, 2)
J3 = I(a3)


# ------------------------------------------------------------------- tables (transcribed)
def derived_table():
    """Result box 'Derived Table VI' of T06.tex, transcribed by the verifier."""
    T = {}
    T['alpha'] = Ivar(4)
    T['beta1'] = (-(D - 2) * (D - 1)) * Ivar(4)
    T['beta2'] = (R(1, 2) * (D - 2)**2) * Ivar(4)
    T['gamma1'] = ((R(1, 2) * (D - 2)**3 * (D - 1)) * Ivar(4) + (4 * (y - 2)) * J1
                   + (14 * y**2 - 56 * y + 44) * J2 + (8 * (y - 2) * (y**2 - 4 * y + 6)) * J3)
    T['gamma2'] = ((R(1, 2) * (D - 2)**2 * y) * Ivar(3) + 4 * J1 + (8 * y - 16) * J2 + (2 * y**2 - 8 * y + 48) * J3
                   + (-12 * (D - 1)) * (I(a2, 2) + I(a3, 3))
                   + (D - 1) * (24 * I(a3, 2) + (-12) * I(y * I(a3))))
    T['gamma3'] = (R(1, 2) * (D - 2)**2) * (y**2 * Ivar(2) + y * Ivar(3)) + (R(1, 2) * (D - 2)**3 * y) * Ivar(3)
    T['delta'] = -Ivar(4)
    T['eps1'] = ((D - 2) * D * Ivar(4) + (2 * (D - 2)) * I(y * Ivar(2)) + (-R(1, 2) * (D - 2)) * I(y**2 * Ivar(2))
                 + (-R(1, 2) * (D - 2) * D) * I(y * Ivar(3)) + (-R(1, 4) * (D - 2)**3) * Ivar(5)
                 + (-(D - 2)**2) * Ivar(4) + (-(D - 2) * (D - 1)) * Ivar(4))
    T['eps2'] = 6 * (I(a2, 3) + I(a3, 4)) + 6 * I(y * I(a3), 2) + (-12) * I(a3, 3)
    T['eps3'] = (-(D - 2) * y) * Ivar(3)
    T['zeta'] = Ivar(4) + (R(1, 2) * (D - 2)) * Ivar(5)
    return T


def printed_table(primes=False, swap=False, eps1='product'):
    """Paper A Table VI (p. 21), transcribed by the verifier from the 800-dpi rendering.
    primes=True restores F -> F' in gamma1 'y I^2[F A^(3)]' and gamma2 'I^2[F A^(3)]'.
    swap=True exchanges the beta1 and beta2 entries.
    eps1='product': '1/2 (D-2) 2D' = 1/2 (D-2) * 2 * D (the 2 is on the baseline);
    eps1='squared': alternative reading 1/2 (D-2)^2 D."""
    X3 = FA(1, 3) if primes else FA(0, 3)        # the disputed F' A^(3)  (F A^(3) as printed)
    T = {}
    T['alpha'] = Ivar(4)
    T['beta1'] = (R(1, 2) * (D - 2)**2) * Ivar(4)
    T['beta2'] = (-(D - 2) * (D - 1)) * Ivar(4)
    T['gamma1'] = ((R(1, 2) * (D - 2)**3 * (D - 1)) * Ivar(4) + (-2 * (D - 1)) * (I(a1, 2) + I(a2, 3) + I(a3, 4))
                   + (12 + 40 * y - 26 * y**2) * (I(a2) + I(a3, 2)) + (8 * (D - 1)) * (I(a2, 2) + I(a3, 3))
                   + (-48 * y + 64 * y**2 - 20 * y**3) * I(a3)
                   + (D - 1) * ((-24) * I(a3, 2) + 28 * I(y * I(a3)) + (-14) * I(y**2 * I(a3)))
                   + (-20 * (D - 1)) * I(y * I(a2) + y * I(X3, 2)))
    T['gamma2'] = ((R(1, 2) * (D - 2)**2 * y) * Ivar(3) + (-32 * y) * (I(a2) + I(X3, 2))
                   + (-12 * (D - 1)) * (I(a2, 2) + I(a3, 3))
                   + (D - 1) * (24 * I(a3, 2) + (-12) * I(y * I(a3))) + (48 * y - 26 * y**2) * I(a3))
    T['gamma3'] = (R(1, 2) * (D - 2)**2) * (y**2 * Ivar(2) + y * Ivar(3)) + (R(1, 2) * (D - 2)**3 * y) * Ivar(3)
    T['delta'] = -Ivar(4)
    c = R(1, 2) * (D - 2) * 2 * D if eps1 == 'product' else R(1, 2) * (D - 2)**2 * D
    T['eps1'] = (c * Ivar(4) + (2 * (D - 2)) * I(y * Ivar(2)) + (-R(1, 2) * (D - 2)) * I(y**2 * Ivar(2))
                 + (-R(1, 2) * (D - 2) * D) * I(y * Ivar(3))
                 + (-R(1, 4) * (D - 2)**3) * Ivar(5) + (-(D - 2)**2) * Ivar(4) + (-(D - 2) * (D - 1)) * Ivar(4)
                 + (I(a1, 3) + I(a2, 4) + I(a3, 5))
                 + 10 * I(y * I(a2) + y * I(a3, 2), 2) + (-4) * (I(a2, 3) + I(a3, 4))
                 + 7 * I(y**2 * I(a3), 2) + (-14) * I(y * I(a3), 2) + 12 * I(a3, 3))
    T['eps2'] = 6 * (I(a2, 3) + I(a3, 4)) + 6 * I(y * I(a3), 2) + (-12) * I(a3, 3)
    T['eps3'] = (-(D - 2) * y) * Ivar(3)
    T['zeta'] = Ivar(4) + (R(1, 2) * (D - 2)) * Ivar(5)
    if swap:
        T['beta1'], T['beta2'] = T['beta2'], T['beta1']
    return T


# ------------------------------------------------------------------------------ residual
DOM = sp.QQ.frac_field(p, q, D, H)
NSHIFT = 12


def apply_table(T):
    """sum_X X[f_X] / y^(p+q), times y^NSHIFT, as a Poly in a, b, y."""
    tot = 0
    for o, f in T.items():
        for k, Ck in OPC[o].items():
            fk = dk(f, k)
            for nn, c in fk.items():
                tot += Ck * c * y**(nn + NSHIFT)
    return tot


LHS_POLY = sp.Poly(sum(Ck * sp.ff(q, k) * y**(NSHIFT - k) for k, Ck in LHC.items()), a, b, y, domain=DOM)


def residual(T):
    return sp.Poly(apply_table(T), a, b, y, domain=DOM) - LHS_POLY


def table_poly(T):
    return sp.Poly(apply_table(T), a, b, y, domain=DOM)


def diff_rows(T1, T2):
    out = {}
    for o in OPS:
        d = T1[o] - T2[o]
        d = {k: sp.factor(sp.cancel(v)) for k, v in d.items()}
        d = {k: v for k, v in d.items() if v != 0}
        out[o] = d
    return out


if __name__ == '__main__':
    print('Box phi(y) from (62)+(33):', sp.factor(sp.expand(box(f0))), '  [should be H^2((4y-y^2)P2 + D(2-y)P1)]')
    print('Engine cross-check vs brute force (D=4 Cartesian, generic f):')
    for k, v in engine_crosscheck().items():
        print(f'   {k:20s}: {v}')
    print()
    print('derived table (T06.tex result box) : residual == 0 :', residual(derived_table()).is_zero)
    for pr, sw in [(False, False), (True, False), (False, True), (True, True)]:
        r = residual(printed_table(pr, sw))
        print(f'printed, primes restored={pr!s:5s}, beta swap={sw!s:5s}: residual == 0 : {r.is_zero}'
              + ('' if r.is_zero else f'   ({len(r.terms())} monomials)'))
    r = residual(printed_table(True, True, 'squared'))
    print('printed, both corrections, eps1 read as 1/2(D-2)^2 D   : residual == 0 :', r.is_zero)
    print()
    # exact form of the residuals
    cB = R(1, 2) * (D - 2) * (3 * D - 4)
    Tb = {o: Fn() for o in OPS}
    Tb['beta1'] = cB * Ivar(4)
    Tb['beta2'] = (-cB) * Ivar(4)
    rb = table_poly(Tb)
    print('residual(primes only) == c (beta1-beta2)[I^4], c=(D-2)(3D-4)/2 :',
          (residual(printed_table(True, False)) - rb).is_zero)
    h = FA(0, 3) - FA(1, 3)                         # (F - F') A'''
    Tp = {o: Fn() for o in OPS}
    Tp['gamma1'] = (-20 * (D - 1)) * I(y * I(h, 2))
    Tp['gamma2'] = (-32 * y) * I(h, 2)
    print('residual(beta swap only) == gamma1[-20(D-1)I[yI^2[(F-F\')A\'\'\']]] + gamma2[-32y I^2[(F-F\')A\'\'\']] :',
          (residual(printed_table(False, True)) - table_poly(Tp)).is_zero)
    # kernel element
    fK = 4 * J1 + (40 * y - 16) * J2 + (28 * y**2 - 56 * y + 48) * J3
    K = {o: Fn() for o in OPS}
    K['gamma2'] = -fK
    K['gamma1'] = (2 - y) * fK + (-(D - 1) / 2) * I(fK)
    K['eps1'] = R(1, 4) * I(fK, 2)
    print('kernel element K[f] sums to zero                                  :', table_poly(K).is_zero)
    dr = diff_rows(printed_table(True, True), derived_table())
    print('printed(corrected) - derived, rows that differ:', [o for o in OPS if dr[o]])
    ok = all(not {k: v for k, v in (Fn(dr[o]) - K[o]).items() if sp.cancel(v) != 0} for o in OPS)
    print('printed(corrected) - derived == K[f] row by row                   :', ok)
