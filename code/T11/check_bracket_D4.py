"""check_bracket_D4.py -- T11 sequential pass (resumed): the CC-CC bracket of Paper A (66) vanishes identically for
x != x' at D = 4 (exact, symbolic), and the grading of the local basis that the classification of the local terms uses.

Paper A = Boran, Kahya, Park, arXiv:1409.7753v2.

Purpose
 (A) Independent, exact confirmation of the fact behind ledger item T08-1.  T08 checked it numerically (50-60 digits,
     check_D4_endtoend.py, check_RR_D4.py); here it is a symbolic identity.  At D = 4 the bracket of (66)
        B4 = C1a t t' A + C2a s^2 A + C3a s (t + t') A + Cb s q Bp + C1c t t' C + C2c s^2 C + C3c s (t + t') C ,
     t = d0^2, t' = d0'^2, q = d0 d0', s = nabla^2 (= nabla'^2 on functions of x - x'), uses
       * the seven coefficients implied by (60) (T04 output (4); T04-2 for C1c, C3c), at D = 4:
         (C1a, C2a, C3a, Cb, C1c, C2c, C3c) = (-12, -4, 8, 4, 9, 1, -3);
       * the D = 4 propagators (T02 (2), T08 Sec. "D=4 finite parts by hand"): A = N(4/y - 2 ln y) + const, and
         B = C = F = 4N/y (the B- and C-type masses (D-2)H^2 and 2(D-3)H^2 both equal xi R = 2H^2 at D = 4).
         The constant and the k ln(aa') part of i Delta_A are annihilated by every structure (each carries d0^2 d0'^2,
         nabla^2 d0'^2, nabla^2 d0^2 or nabla^4 acting on a function of eta + function of eta' or on a constant).
     Expected: B4 = 0 identically (x != x').  Controls: the printed (67) values C1c = 2(D-2)/(D-3), C3c = (D-1)/((D-3)(D-2))
     (-> 4 and 3/2 at D = 4) give B4 != 0; each propagator type alone gives B4 != 0.
 (B) Grading of the local basis S1..S9 of T10/T11 by powers of H at fixed a (the "n" of the chapter): only S1, S7, S8
     have an H^0 part (a^-2 (d^2)^2, a^-2 nabla^2 d^2, a^-2 nabla^4), and these three are linearly independent.  With the
     general symmetric kernel of seq_check.py (2) (x5 = 2(D-2) x1, x6 = (D-2) x2 - (D-2)^2 x1, x9 = D x7), a symmetric
     local kernel with no H^0 part lies in span{S2 + (D-2) S6, S3, S4} = span{V[P2], V[P3], V[P4]} (T10 vertices).

Method: SymPy, exact.  (A) explicit functions of (eta, eta', r) with H = 1 (a = -1/eta), nabla^2 = d_r^2 + (2/r) d_r on
functions of r = |x - x'| (three spatial dimensions).  (B) operators applied to f(eta) e^{i k.x} with a symbolic
H, a(eta) = -1/(H eta), then H -> 0 at fixed a (eta = -1/(H a0) + t, t fixed).
Expected result: see expected_output/check_bracket_D4.txt.  Runtime: about 10 s.
"""
import sympy as sp

eta, etap, r = sp.symbols('eta etap r', real=True)
H = sp.Integer(1)
a, ap = -1 / (H * eta), -1 / (H * etap)
y = a * ap * H**2 * (r**2 - (eta - etap) ** 2)


def t(g):
    return sp.diff(g, eta, 2)


def tp(g):
    return sp.diff(g, etap, 2)


def q(g):
    return sp.diff(g, eta, etap)


def s(g):
    return sp.diff(g, r, 2) + 2 / r * sp.diff(g, r)


A = 4 / y - 2 * sp.log(y)          # units N = H^2/(16 pi^2) = 1
F = 4 / y
Bp = F
Cc = F


def bracket(C1a, C2a, C3a, Cb, C1c, C2c, C3c, A=A, Bp=Bp, Cc=Cc):
    return (C1a * t(tp(A)) + C2a * s(s(A)) + C3a * s(t(A) + tp(A)) + Cb * s(q(Bp))
            + C1c * t(tp(Cc)) + C2c * s(s(Cc)) + C3c * s(t(Cc) + tp(Cc)))


def num_check(expr, pts):
    return [sp.N(expr.subs({eta: e, etap: ep, r: rr}), 30) for (e, ep, rr) in pts]


PTS = [(-1, -2, sp.Rational(3, 2)), (-sp.Rational(1, 3), -sp.Rational(5, 4), sp.Rational(7, 5)),
       (-2, -sp.Rational(9, 7), sp.Rational(1, 3))]


def part_A():
    print('=== (A) bracket of (66) at D = 4, exact')
    D = sp.Integer(4)
    C60 = dict(C1a=-4 * (D - 1) / (D - 3), C2a=-2 * (D - 2) / (D - 3), C3a=4 * (D - 2) / (D - 3), Cb=4,
               C1c=2 * (D - 1) ** 2 / ((D - 3) * (D - 2)), C2c=2 / ((D - 3) * (D - 2)), C3c=-2 * (D - 1) / ((D - 3) * (D - 2)))
    print('  coefficients from (60) at D=4:', C60)
    B4 = bracket(**C60)
    B4s = sp.simplify(sp.together(sp.expand(B4)))
    print('  B4 with the (60) coefficients, simplified:', B4s)
    # also the ln y and the 1/y parts separately (A = 4/y - 2 ln y):
    B4_log = sp.simplify(bracket(C60['C1a'], C60['C2a'], C60['C3a'], 0, 0, 0, 0, A=-2 * sp.log(y)))
    B4_pow = sp.simplify(bracket(C60['C1a'], C60['C2a'], C60['C3a'], C60['Cb'], C60['C1c'], C60['C2c'], C60['C3c'], A=F))
    print('  ln-y part alone (only A contributes):  numerically at 3 points:', num_check(B4_log, PTS))
    print('  1/y parts alone (A -> F):               numerically at 3 points:', num_check(B4_pow, PTS))
    print('  sum of the two (must be 0):            ', sp.simplify(B4_log + B4_pow))
    C67 = dict(C60, C1c=2 * (D - 2) ** 2 / ((D - 3) * (D - 2)), C3c=(D - 1) / ((D - 3) * (D - 2)))
    B4p = bracket(**C67)
    print('  control, printed (67) C1c, C3c (=', C67['C1c'], ',', C67['C3c'], '): numerically at 3 points:',
          num_check(B4p, PTS))
    for lab, kw in (('A only', dict(C60, Cb=0, C1c=0, C2c=0, C3c=0)),
                    ('B only', dict(C1a=0, C2a=0, C3a=0, Cb=4, C1c=0, C2c=0, C3c=0)),
                    ('C only', dict(C60, C1a=0, C2a=0, C3a=0, Cb=0))):
        print('  control, %-6s: numerically at 3 points:' % lab, num_check(bracket(**kw), PTS))
    return B4s


def part_B():
    print('\n=== (B) H^0 ("n = 0") parts of the local basis S1..S9 (fixed a), and the symmetric kernels without them')
    Hs, a0, tt, k2 = sp.symbols('H a0 t k2', positive=True)
    D = sp.Symbol('D')
    f = sp.Function('f')
    et = -1 / (Hs * a0) + tt                 # eta near eta' with a(eta') = a0; t = eta - eta'
    aa = -1 / (Hs * et)                      # a(eta)

    def d0(g):
        return sp.diff(g, tt)                # d/d eta at fixed spatial point

    def box(g):                              # (62): Box = -a^-2 d0^2 - (D-2) H a^-1 d0 + a^-2 nabla^2, nabla^2 -> -k2
        return -aa**-2 * d0(d0(g)) - (D - 2) * Hs / aa * d0(g) - k2 * aa**-2 * g

    def lap(g):
        return -k2 * g

    S = {'S1': lambda g: aa**2 * box(box(g)), 'S2': lambda g: Hs**2 * aa**2 * box(g), 'S3': lambda g: Hs**4 * aa**2 * g,
         'S4': lambda g: Hs**2 * lap(g), 'S5': lambda g: Hs * aa * d0(box(g)), 'S6': lambda g: Hs**3 * aa * d0(g),
         'S7': lambda g: lap(box(g)), 'S8': lambda g: aa**-2 * lap(lap(g)), 'S9': lambda g: Hs / aa * d0(lap(g))}
    g = f(tt)
    lead = {}
    for c, op in S.items():
        e = op(g)
        e0 = sp.simplify(sp.limit(sp.simplify(e), Hs, 0))
        lead[c] = sp.expand(e0)
        print('  %s: H^0 part = %s' % (c, lead[c]))
    # linear independence of the H^0 parts of S1, S7, S8
    x1, x7, x8 = sp.symbols('x1 x7 x8')
    comb = sp.expand(x1 * lead['S1'] + x7 * lead['S7'] + x8 * lead['S8'])
    eqs = sp.Poly(comb, *[sp.Derivative(f(tt), (tt, j)) for j in (4, 2)], f(tt), k2).coeffs()
    sol = sp.solve(eqs, [x1, x7, x8], dict=True)
    print('  x1 S1 + x7 S7 + x8 S8 has zero H^0 part only for:', sol)
    # symmetric space (seq_check (2)): x5 = 2(D-2) x1, x6 = (D-2) x2 - (D-2)^2 x1, x9 = D x7 ; impose x1 = x7 = x8 = 0
    xs = sp.symbols('y1:10')
    symsol = {xs[4]: 2 * (D - 2) * xs[0], xs[5]: (D - 2) * xs[1] - (D - 2) ** 2 * xs[0], xs[8]: D * xs[6]}
    gen = {('S%d' % (i + 1)): symsol.get(xs[i], xs[i]) for i in range(9)}
    red = {c: sp.simplify(v.subs({xs[0]: 0, xs[6]: 0, xs[7]: 0})) for c, v in gen.items()}
    print('  general symmetric kernel with x1 = x7 = x8 = 0:', {c: v for c, v in red.items() if v != 0})
    print('  = y2 (S2 + (D-2) S6) + y3 S3 + y4 S4 = y2 V[P2] + y3 V[P3] + y4 V[P4]  (T10 counterterm vertices)')


if __name__ == '__main__':
    B4s = part_A()
    print('\n  RESULT (A): bracket of (66) vanishes identically at D = 4 for x != x\':', B4s == 0)
    part_B()
