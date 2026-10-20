"""
seq_check.py -- T06 sequential pass: independent exact re-test of Paper A Table VI.

Purpose
    Adversarial re-check, written from scratch for the sequential pass (imports
    nothing from the other T06 scripts).  It tests the identity
        F(y) d0^2 d0'^2 A(y) = sum_X  X[f_X(y)]
    for the eleven external operators of Paper A (80)-(90), with
      (i)   the derived table of T06 (notes, result box 'Derived Table VI');
      (ii)  the printed Table VI, transcribed again from the 600-dpi render of p. 21;
      (iii) the printed table with each single correction and with both
            (beta1 <-> beta2 exchange; prime restored on F in the last gamma1 term
            and in the -32y(...) term of gamma2);
      (iv)  the alternative eps1 reading 1/2 (D-2)^2 D instead of 1/2 (D-2) 2D;
      (v)   the kernel relation gamma2[f] = gamma1[(2-y) f - (D-1)/2 I[f]] + 1/4 eps1[I^2 f].
Equations checked
    Paper A Table VI (target); inputs only (33), (62), (80)-(90), (68) (I = d/dy^-1 on powers).
Method
    Explicit conformal coordinates with H = 1: a = -1/eta, a' = -1/eta',
    y = (r^2 - (eta-eta')^2)/(eta eta'), radial Laplacian d_r^2 + (D-2)/r d_r,
    Box = -eta^2 d_eta^2 + (D-2) eta d_eta + eta^2 Lap  (Paper A (62)).
    F = y^p, A = y^q with fixed rational p, q; every table entry is a finite sum
    c_k y^(p+q+k); I[y^s] = y^(s+1)/(s+1) (zero constants, generic powers).
    For each operator X, X[y^sigma]/y^sigma is computed with symbolic sigma and D,
    then evaluated exactly at three points with y0 in {2, 2, 4} (one with irrational r).
    The residual is an exact rational function of D; it must vanish identically.
Expected result
    derived: 0; printed with both corrections: 0; every other variant: nonzero
    (the eps1 alternative reading leaves a residual proportional to D(D-2)(D-4)).
Runtime
    about 1-2 minutes, single process.
"""
import sympy as sp

D, sig = sp.symbols('D sigma')
e, ep, r = sp.symbols('eta etap r')
a, b = -1/e, -1/ep
yexp = (r**2 - (e - ep)**2)/(e*ep)


def lap(f):
    return sp.diff(f, r, 2) + (D - 2)/r*sp.diff(f, r)


def box(f):
    return -e**2*sp.diff(f, e, 2) + (D - 2)*e*sp.diff(f, e) + e**2*lap(f)


m, n = a*b, a**2 + b**2
OPS = {
    'alpha': lambda f: m**2*box(box(f)),
    'beta1': lambda f: m**2*box(f),
    'beta2': lambda f: m*n*box(f),
    'gamma1': lambda f: m**2*f,
    'gamma2': lambda f: m*n*f,
    'gamma3': lambda f: m*(a + b)**2*f,
    'delta': lambda f: n*lap(box(f)),
    'eps1': lambda f: m*lap(f),
    'eps2': lambda f: n*lap(f),
    'eps3': lambda f: (a + b)**2*lap(f),
    'zeta': lambda f: lap(lap(f)),
}

POINTS = [  # (eta, eta', r): y0 = 2, 2, 4
    (sp.Integer(-1), sp.Rational(-1, 2), sp.sqrt(5)/2),
    (sp.Integer(-1), sp.Integer(-2), sp.sqrt(5)),
    (sp.Integer(-1), sp.Rational(-1, 3), sp.Rational(4, 3)),
]


def ratio_at(expr_of_ysig, pt):
    """(expression containing y^sigma) / y^sigma at a point, exact (y0 = 2 or 4)."""
    sub = {e: pt[0], ep: pt[1], r: pt[2]}
    y0 = sp.nsimplify(yexp.subs(sub))
    Ys = sp.Symbol('Ys', positive=True)
    ex = expr_of_ysig.subs(sub)
    ex = ex.replace(lambda t: t.is_Pow and t.base == y0, lambda t: Ys**t.exp)
    return sp.simplify(sp.powsimp(ex/Ys**sig, force=True)), y0


# operator ratio functions R_X(sigma, D) at each point
RX = []
for pt in POINTS:
    d = {}
    for k, op in OPS.items():
        val, y0 = ratio_at(op(yexp**sig), pt)
        d[k] = (lambda v: (lambda s_, D_: v.subs(sig, s_)))(val)   # exact (no lambdify floats)
    lhs, _ = ratio_at(sp.diff(yexp**sig, e, 2, ep, 2), pt)
    d['_lhs'] = (lambda v: (lambda s_, D_: v.subs(sig, s_)))(lhs)
    d['_y0'] = y0
    RX.append(d)
    print('point', pt, ' y0 =', y0, ' (operator ratios built)')


# ---------- power-function algebra: dict {k: c} = sum c y^(s0+k) ----------
class PF:
    def __init__(self, s0, d=None):
        self.s0, self.d = s0, dict(d or {})

    def __add__(self, o):
        out = dict(self.d)
        for k, c in o.d.items():
            out[k] = out.get(k, 0) + c
        return PF(self.s0, out)

    def __neg__(self):
        return PF(self.s0, {k: -c for k, c in self.d.items()})

    def __sub__(self, o):
        return self + (-o)

    def scale(self, c):
        return PF(self.s0, {k: c*v for k, v in self.d.items()})

    def ypow(self, j):
        return PF(self.s0, {k + j: v for k, v in self.d.items()})

    def poly(self, coeffs):  # multiply by sum_j coeffs[j] y^j
        out = PF(self.s0)
        for j, c in enumerate(coeffs):
            if c != 0:
                out = out + self.ypow(j).scale(c)
        return out


def I(f, nrep=1):
    for _ in range(nrep):
        f = PF(f.s0, {k + 1: c/(f.s0 + k + 1) for k, c in f.d.items()})
    return f


def ff(x, j):
    out = sp.Integer(1)
    for i in range(j):
        out *= (x - i)
    return out


def tables(p, q):
    s0 = p + q
    FA = lambda j: PF(s0, {-j: ff(q, j)})              # F A^(j)
    FpA = lambda j: PF(s0, {-1 - j: p*ff(q, j)})       # F' A^(j)
    FA4 = FA(4)
    I4, I5 = I(FA4, 4), I(FA4, 5)
    a1, a2, a3 = FpA(1), FpA(2), FpA(3)
    J1 = I(a1) + I(a2, 2) + I(a3, 3)
    J2 = I(a2) + I(a3, 2)
    J3 = I(a3)
    R = sp.Rational
    # ---- derived (T06 result box) ----
    der = {
        'alpha': I4,
        'beta1': I4.scale(-(D - 2)*(D - 1)),
        'beta2': I4.scale(R(1, 2)*(D - 2)**2),
        'gamma1': I4.scale(R(1, 2)*(D - 2)**3*(D - 1)) + J1.poly([-8, 4])
                  + J2.poly([44, -56, 14]) + J3.poly([-96, 112, -48, 8]),
        'gamma2': I(FA4, 3).ypow(1).scale(R(1, 2)*(D - 2)**2) + J1.scale(4) + J2.poly([-16, 8])
                  + J3.poly([48, -8, 2])
                  - I(J2.scale(24) + J3.poly([-48, 24])).scale((D - 1)/2),
        'gamma3': (I(FA4, 2).ypow(2) + I(FA4, 3).ypow(1)).scale(R(1, 2)*(D - 2)**2)
                  + I(FA4, 3).ypow(1).scale(R(1, 2)*(D - 2)**3),
        'delta': -I4,
        'eps1': I4.scale((D - 2)*D) + I(I(FA4, 2).ypow(1)).scale(2*(D - 2))
                - I(I(FA4, 2).ypow(2)).scale(R(1, 2)*(D - 2))
                - I(I(FA4, 3).ypow(1)).scale(R(1, 2)*(D - 2)*D)
                - I5.scale(R(1, 4)*(D - 2)**3) - I4.scale((D - 2)**2) - I4.scale((D - 2)*(D - 1)),
        'eps2': (I(a2, 3) + I(a3, 4)).scale(6) + I(I(a3).ypow(1), 2).scale(6) - I(a3, 3).scale(12),
        'eps3': I(FA4, 3).ypow(1).scale(-(D - 2)),
        'zeta': I4 + I5.scale(R(1, 2)*(D - 2)),
    }

    # ---- printed Table VI (own transcription, p. 21), with switches ----
    def printed(primes=False, swap=False, eps1_alt=False):
        X3 = a3 if primes else FA(3)           # the two prime-less I^2[F A^(3)]
        t = {}
        b1 = I4.scale(R(1, 2)*(D - 2)**2)
        b2 = I4.scale(-(D - 2)*(D - 1))
        t['alpha'] = I4
        t['beta1'], t['beta2'] = (b2, b1) if swap else (b1, b2)
        t['gamma1'] = (I4.scale(R(1, 2)*(D - 2)**3*(D - 1))
                       - (I(a1, 2) + I(a2, 3) + I(a3, 4)).scale(2*(D - 1))
                       + (I(a2) + I(a3, 2)).poly([12, 40, -26])
                       + (I(a2, 2) + I(a3, 3)).scale(8*(D - 1))
                       + I(a3).poly([0, -48, 64, -20])
                       + (I(a3, 2).scale(-24) + I(I(a3).ypow(1)).scale(28)
                          - I(I(a3).ypow(2)).scale(14)).scale(D - 1)
                       - I(I(a2).ypow(1) + I(X3, 2).ypow(1)).scale(20*(D - 1)))
        t['gamma2'] = (I(FA4, 3).ypow(1).scale(R(1, 2)*(D - 2)**2)
                       - (I(a2) + I(X3, 2)).ypow(1).scale(32)
                       - (I(a2, 2) + I(a3, 3)).scale(12*(D - 1))
                       + (I(a3, 2).scale(24) - I(I(a3).ypow(1)).scale(12)).scale(D - 1)
                       + I(a3).poly([0, 48, -26]))
        t['gamma3'] = ((I(FA4, 2).ypow(2) + I(FA4, 3).ypow(1)).scale(R(1, 2)*(D - 2)**2)
                       + I(FA4, 3).ypow(1).scale(R(1, 2)*(D - 2)**3))
        t['delta'] = -I4
        c1 = R(1, 2)*(D - 2)**2*D if eps1_alt else R(1, 2)*(D - 2)*2*D
        t['eps1'] = (I4.scale(c1) + I(I(FA4, 2).ypow(1)).scale(2*(D - 2))
                     - I(I(FA4, 2).ypow(2)).scale(R(1, 2)*(D - 2))
                     - I(I(FA4, 3).ypow(1)).scale(R(1, 2)*(D - 2)*D)
                     - I5.scale(R(1, 4)*(D - 2)**3) - I4.scale((D - 2)**2) - I4.scale((D - 2)*(D - 1))
                     + (I(a1, 3) + I(a2, 4) + I(a3, 5))
                     + I(I(a2).ypow(1) + I(a3, 2).ypow(1), 2).scale(10)
                     - (I(a2, 3) + I(a3, 4)).scale(4)
                     + I(I(a3).ypow(2), 2).scale(7) - I(I(a3).ypow(1), 2).scale(14) + I(a3, 3).scale(12))
        t['eps2'] = (I(a2, 3) + I(a3, 4)).scale(6) + I(I(a3).ypow(1), 2).scale(6) - I(a3, 3).scale(12)
        t['eps3'] = I(FA4, 3).ypow(1).scale(-(D - 2))
        t['zeta'] = I4 + I5.scale(R(1, 2)*(D - 2))
        return t

    # kernel element K[f], f = 4J1 + (40y-16)J2 + (28y^2-56y+48)J3
    f = J1.scale(4) + J2.poly([-16, 40]) + J3.poly([48, -56, 28])
    ker = {k: PF(s0) for k in OPS}
    ker['gamma2'] = f
    ker['gamma1'] = -f.poly([2, -1]) + I(f).scale((D - 1)/2)
    ker['eps1'] = -I(f, 2).scale(R(1, 4))   # K[f] = gamma2[f] - gamma1[...] - eps1[...] = 0
    return der, printed, ker


def residual(T, p, q, ipt, with_lhs=True):
    d = RX[ipt]
    y0 = d['_y0']
    s0 = p + q
    tot = -d['_lhs'](q, D) if with_lhs else sp.Integer(0)
    for k in OPS:
        for kk, c in T.get(k, PF(s0)).d.items():
            tot += c*d[k](s0 + kk, D)*y0**kk
    return sp.factor(sp.cancel(sp.together(tot)))


PAIRS = [(sp.Rational(3, 7), sp.Rational(5, 11)), (sp.Rational(-2, 9), sp.Rational(13, 5))]
for (p, q) in PAIRS:
    der, printed, ker = tables(p, q)
    variants = [('derived', der),
                ('printed as printed', printed()),
                ('printed, primes only', printed(primes=True)),
                ('printed, beta swap only', printed(swap=True)),
                ('printed, both corrections', printed(primes=True, swap=True)),
                ('both corr., eps1 alt reading', printed(primes=True, swap=True, eps1_alt=True)),
                ('kernel K[f]: sum_X X[K_X] (no LHS)', ker)]
    # printed(corrected) - derived + K[f]  should be identically 0 row by row (as PF dicts)
    pc = printed(primes=True, swap=True)
    rowdiff = {}
    for k in OPS:
        dd = pc[k] - der[k] + ker[k]
        rowdiff[k] = all(sp.simplify(v) == 0 for v in dd.d.values())
    print(f'\n(p,q) = ({p},{q})')
    for name, T in variants:
        wl = not name.startswith('kernel')       # K[f] is tested as sum_X X[K_X] = 0 (no LHS)
        res = [residual(T, p, q, i, with_lhs=wl) for i in range(len(POINTS))]
        print(f'  {name:36s}: ' + ' | '.join('0' if x == 0 else str(x)[:60] for x in res))
    print('  row-by-row: printed(corrected) - derived + K[f] == 0 :', rowdiff)
