"""check_08_independent_jets.py -- independent EXACT pointwise test of Table IV in explicit conformal coordinates.

Sequential pass of T12 (Paper A = arXiv:1409.7753v2, Table IV p. 16, Totals of Tables IX-XIX pp. 22-27,
(112)-(114) p. 13, operators (80)-(90) p. 10).

Purpose
  A second, independent implementation of the decisive test of T08-1: at D = 4 and x != x', the 13 corrected rows of
  Table IV must sum to zero, and so must  sum_X (aa') X[f_X]  built from the corrected Totals (+ the two logarithms of
  T08-1).  Nothing is imported from derived.py, check_02 or check_03: this script has its own transcription of the
  Totals (re-read from the page images in the sequential pass and cross-checked here against printed_inputs.py), its own
  assembly of the rows, and its own evaluation method.
Method
  * Rows: f_X = P0 (1/y)^D + P1 (1/y)^(D-1) + P2 (1/y)^(D-2) + I/y [+ c ln y], D = 4 coefficients by sympy limits;
    (1/y)^(D-k) -> nonlocal part of (112), (113) and of (114) [three versions: correct = (106) applied to (113)
    (ledger T09-2); printed; 'used' = T1+T2+T3, the form that reproduces the printed table]; (aa')^(D/2-1) -> aa'.
  * Evaluation: no (y,u) reduction and no y-space form of Box.  Every operator is applied literally in conformal
    coordinates with H = 1 (H factors out of every term):  eta = -s, eta' = -sp, a = 1/s, a' = 1/sp,
        Box = -s^2 d_s^2 + 2 s d_s + s^2 (d_r^2 + (2/r) d_r)     [ = -a^-2 d_eta^2 - 2 H a^-1 d_eta + a^-2 Lap ]
        Lap = d_r^2 + (2/r) d_r,      y = (r^2 - (s - sp)^2)/(s sp)  [= aa'H^2 Dx^2],   x = y/4,
    by exact truncated Taylor jets in (ds, dr) around a rational point (s0, sp0, r0) (order 2(n_Box + n_Lap)).  Each
    value is A + B log(y0/4) with exact rationals A, B (Python Fractions).
Tested (each at four exact spacelike points)
  (1) corrected rows (booking V5: T07-1/T08 Table XVI, T08-1 logs, T09-2 (114))            expected 0
  (2) corrected LHS  sum_X (aa') X[f_X]                                                     expected 0
  (3) as (1) but without the T08-1 logarithms                                               expected nonzero
  (4) as (1) but with the 'used' (114) (T09-2 not applied)                                  expected nonzero
  (5) as (1) but with the printed Table XVI Total (T07-1 not applied)                       expected nonzero
  (6) the printed Table IV                                                                   expected nonzero
  (7) printed-input LHS minus printed-input rows with the correct (114) (lemma: assembly exact) expected 0
  (8) printed Table IV minus rows from printed Totals + 'used' (114) (no new assembly error)    expected 0
Expected result: (1), (2), (7), (8) give A = B = 0 exactly; (3)-(6) are nonzero.
Runtime: about 25 s (single process).
"""
from fractions import Fraction as Fr
import sympy as sp

D = sp.Symbol('D')
H = sp.Symbol('H', positive=True)
x = sp.Symbol('x', positive=True)
y = sp.Symbol('y', positive=True)
R = sp.Rational
K1 = H**(2*D - 4)*sp.pi**(-D)*sp.gamma(D/2 - 1)**2
K0 = H**(2*D - 4)*sp.pi**(-D)*sp.gamma(D/2)**2
U = H**4/(256*sp.pi**4)          # H^4/(4 pi)^4
U4 = H**4/sp.pi**4
lam, om = sp.log(x)/x, 1/x

# ----------------------------------------------------------------------------------------------------------------
# Totals of Tables IX-XIX (own transcription): (p0, p1, p2, inv) = coefficients of (1/y)^D, (1/y)^(D-1), (1/y)^(D-2)
# (exact in D) and of 1/y (D = 4)
# ----------------------------------------------------------------------------------------------------------------
TP = {
    'alpha': (0, 0, -(D + 2)*(D + 4)*K1/(128*(D - 2)*(D + 1)), -R(3, 32)*U4),
    'beta1': (0, 0, (D - 1)*(D + 2)*(D + 4)*K1/(128*(D + 1)), R(9, 16)*U4),
    'beta2': (0, 0, -(D - 2)*(D + 2)*(D + 4)*K1/(256*(D + 1)), -R(3, 16)*U4),
    'gamma1': ((D - 20)*(D - 2)*(D - 1)*D*(D + 2)*K1/(32*(D + 1)),
               (D - 2)*(D**5 - 35*D**4 + 72*D**3 - 100*D**2 - 320*D + 256)*K1/(256*(D + 1)),
               (D**7 - 51*D**6 + 240*D**5 + 532*D**4 - 5008*D**3 + 7072*D**2 + 1472*D - 5632)*K0
               /(1024*(D - 2)**2*(D + 1)),
               -R(27, 16)*U4),
    'gamma2': (3*(D - 2)*D*(D**2 + D - 2)*K1/(8*(D + 1)),
               (D - 2)*(D**4 + 18*D**3 - 17*D**2 + 8*D + 8)*K1/(64*(D + 1)),
               -(D**7 - 55*D**6 + 536*D**5 - 2424*D**4 + 4916*D**3 - 1840*D**2 - 5552*D + 4544)*K1
               /(1024*(D - 2)*(D + 1)),
               R(3, 16)*U4),
    'gamma3': (0, 0, 0, R(3, 16)*U4),
    'delta': (0, 0, 0, R(1, 32)*U4),
    'eps1': (0, 0, (D**4 + 12*D**3 - 24*D**2 - 20*D + 16)*K1/(64*(D**2 - 1)), R(27, 32)*U4),
    'eps2': (0, 0, -(D - 2)*(13*D**2 + 6*D - 16)*K1/(128*(D**2 - 1)), 0),
    'eps3': (0, 0, (D + 2)*(D + 4)*K0/(32*(D**2 - 1)), -R(1, 16)*U4),
    'zeta': (0, 0, 0, 0),
}
TC = dict(TP)
TC['eps1'] = (0, 0, (D**4 - 12*D**3 + 4*D**2 + 24*D - 32)*K1/(64*(D**2 - 1)), -R(21, 32)*U4)   # T07-1 (T08)
LOGS = {'eps1': R(9, 32)*U4, 'zeta': -R(1, 32)*U4}                                            # T08-1: c ln y

# operators (80)-(90) times aa': list of (a-structure, multiplicity), n_Box, n_Lap.
# p3 = (aa')^3, s2 = (aa')^2 (a^2+a'^2), p2 = (aa')^2, s1 = aa'(a^2+a'^2), p1 = aa'
OPS = {'alpha': ([('p3', 1)], 2, 0), 'beta1': ([('p3', 1)], 1, 0), 'beta2': ([('s2', 1)], 1, 0),
       'gamma1': ([('p3', 1)], 0, 0), 'gamma2': ([('s2', 1)], 0, 0), 'gamma3': ([('p3', 2), ('s2', 1)], 0, 0),
       'delta': ([('s1', 1)], 1, 1), 'eps1': ([('p2', 1)], 0, 1), 'eps2': ([('s1', 1)], 0, 1),
       'eps3': ([('p2', 2), ('s1', 1)], 0, 1), 'zeta': ([('p1', 1)], 0, 2)}

# nonlocal parts at D = 4, {power n of B = Box/H^2: function of x}, 4^-D -> 1/256
N2 = {1: -lam/16, 0: (2*lam - om)/16}                                     # (112)
N1 = {2: -2*lam/256, 1: (8*lam - 2*om)/256, 0: (-8*lam + 4*om)/256}       # (113)
N0_CORRECT = {n + 1: h/24 for n, h in N1.items()}                         # (106)/4^D at D = 4: (1/y)^D = B (1/y)^(D-1)/24
N0_PRINTED = {3: -lam/(12*256), 2: -(lam/3 - om/12)/256, 0: -(-lam/3 + om/6)/256}
N0_USED = {3: -lam/(12*256), 2: (lam/3 - om/12)/256, 0: -(lam/3 - om/6)/256}

PRINTED_TABLE_IV = {('p3', 3, 0): R(9, 5)*lam, ('p3', 2, 0): 9*lam - R(21, 5)*om,
                    ('p3', 1, 0): -R(267, 5)*lam + 51*om, ('p3', 0, 0): R(258, 5)*lam - R(549, 5)*om,
                    ('s2', 3, 0): -R(9, 10)*lam, ('s2', 2, 0): -R(99, 10)*lam - R(9, 10)*om,
                    ('s2', 1, 0): 36*lam - R(51, 2)*om, ('s2', 0, 0): -R(108, 5)*lam + R(174, 5)*om,
                    ('p2', 0, 1): R(128, 5)*lam + R(166, 5)*om, ('p2', 1, 1): -R(64, 5)*lam,
                    ('s1', 0, 1): -4*lam - 2*om, ('s1', 1, 1): 2*lam + 2*om}          # (aa') Lap^2 row: 0


def c4(e):
    """D = 4 value of a Total coefficient in units U."""
    return sp.nsimplify(sp.limit(sp.simplify(e/U), D, 4)) if e != 0 else sp.Integer(0)


def rows(T, N0, logs):
    out = {}
    for X, (strs, nb, nl) in OPS.items():
        p0, p1, p2, inv = T[X]
        f = {}
        for P, NN in ((p0, N0), (p1, N1), (p2, N2)):
            cP = c4(P)
            for n, h in NN.items():
                f[n] = f.get(n, 0) + cP*h
        f[0] = f.get(0, 0) + c4(inv)/(4*x)
        if X in logs:
            f[0] += c4(logs[X])*sp.log(x)          # c ln y = c ln x + c ln 4; the constant is annihilated (Lap)
        for lab, cb in strs:
            for n, h in f.items():
                h = sp.expand(h)
                if h != 0:
                    k = (lab, nb + n, nl)
                    out[k] = sp.expand(out.get(k, 0) + cb*h)
    return {k: v for k, v in out.items() if v != 0}


# ----------------------------------------------------------------------------------------------------------------
# exact truncated jets in (ds, dr); coefficients (A, B) mean A + B*Lg, Lg = log(y0/4)
# ----------------------------------------------------------------------------------------------------------------
def jadd(J1, J2, c=1):
    out = dict(J1)
    for k, (a, b) in J2.items():
        a0, b0 = out.get(k, (Fr(0), Fr(0)))
        out[k] = (a0 + c*a, b0 + c*b)
    return {k: v for k, v in out.items() if v != (0, 0)}


def jmul(J1, J2, N):
    out = {}
    for (i1, j1), (a1, b1) in J1.items():
        for (i2, j2), (a2, b2) in J2.items():
            if i1 + i2 + j1 + j2 > N:
                continue
            assert b1 == 0 or b2 == 0
            k = (i1 + i2, j1 + j2)
            a0, b0 = out.get(k, (Fr(0), Fr(0)))
            out[k] = (a0 + a1*a2, b0 + a1*b2 + b1*a2)
    return {k: v for k, v in out.items() if v != (0, 0)}


def jds(J):
    return {(i - 1, j): (i*a, i*b) for (i, j), (a, b) in J.items() if i > 0}


def jdr(J):
    return {(i, j - 1): (j*a, j*b) for (i, j), (a, b) in J.items() if j > 0}


def jconst(c):
    return {(0, 0): (Fr(c), Fr(0))}


def jinv(c0, var, N):
    return {((k, 0) if var == 0 else (0, k)): (Fr((-1)**k)/Fr(c0)**(k + 1), Fr(0)) for k in range(N + 1)}


def setup(s0, sp0, r0, N):
    S = {(0, 0): (Fr(s0), Fr(0)), (1, 0): (Fr(1), Fr(0))}
    Rr = {(0, 0): (Fr(r0), Fr(0)), (0, 1): (Fr(1), Fr(0))}
    S2 = jmul(S, S, N)
    invR = jinv(r0, 1, N)
    num = jadd(jmul(Rr, Rr, N), jmul(jadd(S, jconst(-sp0)), jadd(S, jconst(-sp0)), N), -1)
    Y = jmul(num, jinv(s0, 0, N), N)
    Y = {k: (v[0]/Fr(sp0), v[1]/Fr(sp0)) for k, v in Y.items()}
    return S, S2, invR, Y


def jbox(J, S, S2, invR, N):
    t1 = jmul(S2, jds(jds(J)), N)
    t2 = jmul(S, jds(J), N)
    t3 = jmul(S2, jadd(jdr(jdr(J)), jmul(invR, jdr(J), N), 2), N)
    return jadd(jadd({k: (-v[0], -v[1]) for k, v in t1.items()}, t2, 2), t3)


def jlap(J, invR, N):
    return jadd(jdr(jdr(J)), jmul(invR, jdr(J), N), 2)


Lg = sp.Symbol('Lg')


def g_jet(gexpr, Y, N):
    """jet of g(y0 + dY); log(y) is written as Lg + 2 log 2 and the log 2 must cancel."""
    y0 = Y[(0, 0)][0]
    y0s = sp.Rational(y0.numerator, y0.denominator)
    dY = {k: v for k, v in Y.items() if k != (0, 0)}
    out, P = {}, jconst(1)
    gexpr = sp.expand(sp.expand_log(gexpr, force=True))
    for k in range(N + 1):
        dk = sp.diff(gexpr, y, k)
        dk = sp.expand(sp.expand_log(dk, force=True).subs(sp.log(y), Lg + 2*sp.log(2)))
        dk = sp.expand(dk.subs(y, y0s))
        A = sp.expand(dk.subs(Lg, 0))
        B = sp.expand((dk - A)/Lg)
        assert A.is_Rational and B.is_Rational, (gexpr, k, dk)
        fac = Fr(1, int(sp.factorial(k)))
        term = {kk: (vv[0]*Fr(int(A.p), int(A.q))*fac, vv[0]*Fr(int(B.p), int(B.q))*fac) for kk, vv in P.items()}
        out = jadd(out, term)
        P = jmul(P, dY, N)
    return out


ASTR = {'p3': lambda a, b: (a*b)**3, 's2': lambda a, b: (a*b)**2*(a*a + b*b), 'p2': lambda a, b: (a*b)**2,
        's1': lambda a, b: a*b*(a*a + b*b), 'p1': lambda a, b: a*b}


def eval_op(lab, nb, nl, gexpr, pt):
    s0, sp0, r0 = pt
    N = 2*(nb + nl)
    S, S2, invR, Y = setup(s0, sp0, r0, N)
    J = g_jet(gexpr, Y, N)
    n = N
    for _ in range(nb):
        J = jbox(J, S, S2, invR, n)
        n -= 2
    for _ in range(nl):
        J = jlap(J, invR, n)
        n -= 2
    v = J.get((0, 0), (Fr(0), Fr(0)))
    w = ASTR[lab](Fr(1)/Fr(s0), Fr(1)/Fr(sp0))
    return v[0]*w, v[1]*w


def sum_rows(rw, pt):
    A = B = Fr(0)
    for (lab, nb, nl), gx in rw.items():
        a_, b_ = eval_op(lab, nb, nl, sp.expand(gx.subs(x, y/4)), pt)
        A, B = A + a_, B + b_
    return A, B


def lhs(T, logs, pt):
    A = B = Fr(0)
    for X, (strs, nb, nl) in OPS.items():
        p0, p1, p2, inv = T[X]
        f = c4(p0)*y**-4 + c4(p1)*y**-3 + c4(p2)*y**-2 + c4(inv)/y
        if X in logs:
            f += c4(logs[X])*sp.log(y/4)
        if f == 0:
            continue
        for lab, cb in strs:
            a_, b_ = eval_op(lab, nb, nl, f, pt)
            A, B = A + cb*a_, B + cb*b_
    return A, B


if __name__ == '__main__':
    # transcription cross-check against printed_inputs.py (independent transcriptions of the same pages)
    import printed_inputs as PI
    ok = True
    for X, (p0, p1, p2, inv) in TP.items():
        t = PI.TOTALS[X]
        for mine, theirs in ((p0, t['p0']), (p1, t['p1']), (p2, t['p2']), (inv, t['inv'])):
            if sp.simplify(sp.sympify(mine) - sp.sympify(theirs)) != 0:
                ok = False
                print('   transcription mismatch:', X, mine, theirs)
    print('Transcription of the Totals identical to printed_inputs.py:', ok)
    print('D = 4 coefficients (units U = H^4/(4pi)^4; inv = 256 x coefficient of 1/y in H^4/pi^4):')
    for X in TP:
        extra = f'   corrected (T07-1): {[c4(v) for v in TC[X]]}' if TC[X] != TP[X] else ''
        print(f'   {X:7s} {[c4(v) for v in TP[X]]}{extra}')
    RC = rows(TC, N0_CORRECT, LOGS)
    variants = [
        ('(1) corrected rows (V5)', lambda pt: sum_rows(RC, pt), 'zero'),
        ('(2) corrected LHS sum_X (aa\') X[f_X]', lambda pt: lhs(TC, LOGS, pt), 'zero'),
        ('(3) corrected rows without the T08-1 logs', lambda pt: sum_rows(rows(TC, N0_CORRECT, {}), pt), 'nonzero'),
        ('(4) corrected rows with the used (114)', lambda pt: sum_rows(rows(TC, N0_USED, LOGS), pt), 'nonzero'),
        ('(5) corrected rows with printed Table XVI', lambda pt: sum_rows(rows(TP, N0_CORRECT, LOGS), pt), 'nonzero'),
        ('(6) printed Table IV', lambda pt: sum_rows(PRINTED_TABLE_IV, pt), 'nonzero'),
        ('(7) printed-input LHS - rows(printed Totals, correct (114))',
         lambda pt: tuple(u_ - v_ for u_, v_ in zip(lhs(TP, {}, pt), sum_rows(rows(TP, N0_CORRECT, {}), pt))), 'zero'),
        ('(8) printed Table IV - rows(printed Totals, used (114))',
         lambda pt: tuple(u_ - v_ for u_, v_ in zip(sum_rows(PRINTED_TABLE_IV, pt),
                                                     sum_rows(rows(TP, N0_USED, {}), pt))), 'zero'),
    ]
    rw8 = rows(TP, N0_USED, {})
    same = all(sp.simplify(rw8.get(k, 0) - PRINTED_TABLE_IV.get(k, 0)) == 0 for k in set(rw8) | set(PRINTED_TABLE_IV))
    print('Rows from printed Totals + used (114) identical to the printed Table IV, row by row:', same)
    pts = [(Fr(1, 2), Fr(3), Fr(15, 4)), (Fr(5, 4), Fr(9, 2), Fr(109, 20)), (Fr(2, 7), Fr(3, 11), Fr(1, 3)),
           (Fr(9, 5), Fr(1, 8), Fr(17, 6))]
    allok = True
    for pt in pts:
        y0 = (pt[2]**2 - (pt[0] - pt[1])**2)/(pt[0]*pt[1])
        assert y0 > 0
        print(f'point (s, s\', r) = ({pt[0]}, {pt[1]}, {pt[2]}),  y0 = {y0}   [value = A + B log(y0/4)]')
        for nm, fn, exp in variants:
            A, B = fn(pt)
            val = float(A) + float(B)*float(sp.log(sp.Rational(y0.numerator, y0.denominator)/4))
            iszero = (A == 0 and B == 0)
            allok &= (iszero == (exp == 'zero'))
            print(f'   {nm:58s} A = {str(A):>26s}  B = {str(B):>18s}  ({val:.5g})  expected {exp}')
    print('ALL EXPECTATIONS MET:', allok)
