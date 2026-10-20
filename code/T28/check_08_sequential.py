"""
check_08_sequential.py  --  T28 sequential pass: independent checks of the inherited/new split and of the corrected d_i.

Purpose / what is checked
  (a) EXACT RATIONAL ARITHMETIC (Python fractions, no sympy), with the printed second forms RE-TYPED here from the
      400 dpi page images (an independent transcription of C (36)-(38), B (154)-(156), B (161)-(163), A (125)-(127)):
        (a1) Laurent data (pole, finite, gamma) of the printed C d2, d3, d4 and of the correct combination of the printed
             expansions  V2 = -A + K + w8 X,  w8 = 8(D-1)/(D-2);  NEW = printed C - V2 (the error made in C's step);
        (a2) the forensic identities of check_03 at 12 rational values of D (exact equality of rational functions):
             R_C2 = R_K2 + 4(D-1) R_X2 ;  2 R_C3 = -R_A3 + R_K3' + w8 R_X3 (R_K3': B (155) with -1376 -> +1376) ;
             R_C4 + R_A4 - R_K4 = Y4,  Y4 = -(D-2)^2 (9D^4-71D^3-256D^2-400D+184)/(8(D-4)(D-3)(D-1)^2) ;
             gamma: g_C2 = -g_K2 + 12 g_X2 ;  g_C3 = -g_A3 + g_K3 + 12 (-17/36) ; constants c_C = c_K - c_A.
  (b) GAMMA RULE.  Every expression of the papers' closed-form type, K [Gamma(D/2) P(D)/((D-4)(D-3)) + Gamma(D-1)/Gamma(D/2)
      (q(D) + p(D) pi cot(pi D/2)) + regular], has gamma coefficient = -residue/2 at D = 4.  Tested on the printed C d1..d5
      (exact fractions) and on the corrected d_j (sympy Laurent data of derived.py).
  (c) MPMATH LAURENT EXTRACTION of the corrected d_j (R3 and R2, A booking V5) from the exact closed forms at D = 4 +- eps
      (eps = 1e-20, 120 digits; 70 digits are not enough near the pole of cot), compared with derived.py's sympy series: pole and finite part including the gamma term.
  (d) C (35), (39) versus w8 x B (160), (164) closed forms, numerically (pole and finite part incl. gamma).
Expected result: every comparison 'True'; NEW parts d2 (0, -1/2, -205/9), d3 (15449/240, -610/9, 17) [vs CL:
  (563/80, 26/3, 0)], d4 (1402/3, -115/3, -2188/9); gamma rule violated by the printed d2, d3, d4 only.
Runtime ~ 40 s (dominated by the sympy part of derived.py, imported for the corrected expressions).
"""
from fractions import Fraction as Fr
import mpmath as mp
import sympy as sp
import derived as DV
import corrected_inputs as CI

F = Fr


# ------------------------------------------------------------------ minimal exact polynomial / rational calculus
def pval(c, x):
    """c: coefficients from the highest power down."""
    r = F(0)
    for a in c:
        r = r * x + a
    return r


def pder(c):
    n = len(c) - 1
    return [a * (n - k) for k, a in enumerate(c[:-1])]


def pmul(*ps):
    out = [F(1)]
    for p in ps:
        res = [F(0)] * (len(out) + len(p) - 1)
        for i, a in enumerate(out):
            for j, b in enumerate(p):
                res[i + j] += a * b
        out = res
    return out


def lin(r):            # (D - r)
    return [F(1), F(-r)]


class RatPole:
    """f(D) = N(D) / ((D-4) Q(D)) with Q(4) != 0.  pole = N(4)/Q(4), finite = d/dD[N/Q] at D = 4."""

    def __init__(self, N, Q):
        self.N, self.Q = [F(a) for a in N], [F(a) for a in Q]

    def __call__(self, x):
        return pval(self.N, x) / ((x - 4) * pval(self.Q, x))

    def laurent(self):
        n4, q4 = pval(self.N, F(4)), pval(self.Q, F(4))
        dn, dq = pval(pder(self.N), F(4)), pval(pder(self.Q), F(4))
        return n4 / q4, (dn * q4 - n4 * dq) / q4**2

    def times_poly_over(self, num, den):
        """multiply by num(D)/den(D) (polynomials, den(4) != 0)."""
        return RatPole(pmul(self.N, num), pmul(self.Q, den))


def add_laurent(*items):
    """items: (coef, (pole, finite, gamma))."""
    return tuple(sum(c * t[k] for c, t in items) for k in range(3))


# ------------------------------------------------------- re-typed printed second forms (400 dpi page images)
# C (36)-(38) v3 = Erratum (2)-(4)
C2 = (RatPole([8, -127, 782, -2465, 4386, -4536, 2848, -1016, 192], pmul([16], lin(3), lin(1), lin(1), lin(1))),
      F(-327, 80), F(-98, 9))
C3 = (RatPole([45, -650, 3435, -8520, 10114, -4456, -178], pmul([160], lin(3), lin(1))), F(-33421, 3600), F(2163, 80))
C4 = (RatPole([-36, 459, -2070, 7695, -14290, -316, 20804, -7440], pmul([72], lin(3), lin(1), lin(1))),
      F(2759, 540), F(-2327, 9))
# B (154)-(156) second forms (kinetic)
K2 = (RatPole([4, -64, 396, -1239, 2111, -1886, 742, 44, -72], pmul([8], lin(3), lin(1), lin(1), lin(1))),
      F(-4), F(205, 18))
K3 = (RatPole([9, -150, 914, -2774, 4596, -3960, -1376], pmul([16], lin(3), lin(1))), F(-9), F(98, 3))
K3p = (RatPole([9, -150, 914, -2774, 4596, -3960, 1376], pmul([16], lin(3), lin(1))), F(-9), F(98, 3))
K4 = (RatPole([-4, 56, -281, 638, -608, 108, 96], pmul([8], lin(3), lin(1))), F(5), F(-65, 3))
# B (161)-(163) second forms (cross, kappa~^2 normalization)
X2 = (RatPole(pmul(lin(2), lin(2), [1, -4, -24, 84]), pmul([64], lin(3), lin(1), lin(1))), F(0), F(1, 24))
X3 = (RatPole(pmul(lin(2), lin(2), [20, -187, 696, -1180, 704]), pmul([128], lin(3), lin(1), lin(1))), F(0), F(-17, 9))
X4 = (RatPole(pmul([-1], lin(2), lin(2), lin(2), lin(2), [9, -71, 256, -400, 184]), pmul([256], lin(3), lin(1), lin(1))),
      F(0), F(55, 108))
# A (125)-(127) second forms
A2 = (None, F(7, 80), F(0))
A3 = (RatPole([F(3, 40)], [1]), F(1021, 3600), F(-3, 80))
A4 = (RatPole([F(2, 9)], [1]), F(-59, 540), F(-1, 9))
# C (35), (39); B (160), (164) second forms
C1 = (RatPole(pmul([-1], lin(2)), pmul([2], lin(3), lin(1))), F(0), F(1, 6))
C5 = (RatPole(pmul([-1], lin(2), lin(2)), pmul(lin(3), lin(1))), F(0), F(2, 3))


def laur(item):
    R, c, g = item
    if R is None:
        return (F(0), c, g)
    p, f = R.laurent()
    return (p, f + c, g)


def w8(R):
    return R.times_poly_over([8, -8], [1, -2])           # 8(D-1)/(D-2)


def laur_w8(item):
    R, c, g = item
    p, f = w8(R).laurent()
    return (p, f + 12 * c, 12 * g)                       # constants and gamma terms get w8(4) = 12


ok_all = True


def report(label, cond):
    global ok_all
    ok_all &= bool(cond)
    print('  %-86s %s' % (label, bool(cond)))


print('(a1) exact Laurent data from the re-typed printed second forms (pole, finite, gamma)')
V2 = {2: add_laurent((-1, laur(A2)), (1, laur(K2)), (1, laur_w8(X2))),
      3: add_laurent((-1, laur(A3)), (1, laur(K3)), (1, laur_w8(X3))),
      4: add_laurent((-1, laur(A4)), (1, laur(K4)), (1, laur_w8(X4)))}
CL3 = add_laurent((-1, laur(A3)), (1, laur(K3p)), (1, laur_w8(X3)), (12 * (F(-17, 36) - F(-17, 9)), (0, 0, 1)))
PR = {2: laur(C2), 3: laur(C3), 4: laur(C4)}
NEW = {i: tuple(PR[i][k] - V2[i][k] for k in range(3)) for i in (2, 3, 4)}
for i in (2, 3, 4):
    print('  d%d printed C %s ; V2 %s ; NEW = printed - V2 %s' % (i, PR[i], V2[i], NEW[i]))
print('  d3 CL (C-like inputs) %s ; printed - CL %s' % (CL3, tuple(PR[3][k] - CL3[k] for k in range(3))))
report('NEW d2 = (0, -1/2, -205/9)', NEW[2] == (0, F(-1, 2), F(-205, 9)))
report('NEW d3 = (15449/240, -610/9, 17)', NEW[3] == (F(15449, 240), F(-610, 9), 17))
report('d3: printed - CL = (563/80, 26/3, 0)', tuple(PR[3][k] - CL3[k] for k in range(3)) == (F(563, 80), F(26, 3), 0))
report('NEW d4 = (1402/3, -115/3, -2188/9)', NEW[4] == (F(1402, 3), F(-115, 3), F(-2188, 9)))
rows, cor = DV.compare()
for i in (2, 3, 4):
    report('agrees with derived.py (sympy): printed, V2 and NEW for d%d' % i,
           tuple(PR[i]) == tuple(rows[i]['printed']) and tuple(V2[i]) == tuple(rows[i]['V2'])
           and tuple(NEW[i]) == tuple(rows[i]['new_vs_V2']))

print('(a2) forensic identities, exact rational arithmetic at 12 values of D')
Ds = [F(n, d) for n, d in ((7, 3), (11, 5), (13, 7), (9, 2), (17, 3), (23, 4), (31, 6), (5, 1), (6, 1), (29, 5),
                           (41, 9), (53, 7))]


def Y4(x):
    return -(x - 2)**2 * (9*x**4 - 71*x**3 - 256*x**2 - 400*x + 184) / (8 * (x - 4) * (x - 3) * (x - 1)**2)


def w8v(x):
    return 8 * (x - 1) / (x - 2)


report('R_C2 = R_K2 + 4(D-1) R_X2', all(C2[0](x) == K2[0](x) + 4 * (x - 1) * X2[0](x) for x in Ds))
report('R_C2 != R_K2 + w8 R_X2 (difference = (D-4)/2 w8 R_X2)',
       all(C2[0](x) - K2[0](x) - w8v(x) * X2[0](x) == (x - 4) / 2 * w8v(x) * X2[0](x) for x in Ds)
       and C2[0](Ds[0]) != K2[0](Ds[0]) + w8v(Ds[0]) * X2[0](Ds[0]))
report('2 R_C3 = -R_A3 + R_K3\' + w8 R_X3', all(2 * C3[0](x) == -A3[0](x) + K3p[0](x) + w8v(x) * X3[0](x) for x in Ds))
report('R_C4 + R_A4 - R_K4 = Y4 (sign of 256 D^2 flipped, prefactor (D-2)^2/8)',
       all(C4[0](x) + A4[0](x) - K4[0](x) == Y4(x) for x in Ds))
report('gamma: g_C2 = -g_K2 + 12 g_X2', C2[2] == -K2[2] + 12 * X2[2])
report('gamma: g_C3 = -g_A3 + g_K3 + 12 (-17/36)', C3[2] == -A3[2] + K3[2] + 12 * F(-17, 36))
report('constants: c_C = c_K - c_A for d2, d3, d4',
       C2[1] == K2[1] - A2[1] and C3[1] == K3[1] - A3[1] and C4[1] == K4[1] - A4[1])

print('(b) gamma rule  gamma coefficient = -residue/2')
for i, it in ((1, C1), (2, C2), (3, C3), (4, C4), (5, C5)):
    p, f, g = laur(it)
    print('  printed C d%d: residue %s, gamma %s, -residue/2 %s -> rule %s' % (i, p, g, -p / 2, g == -p / 2))
report('rule holds for printed d1, d5 and fails for printed d2, d3, d4',
       laur(C1)[2] == -laur(C1)[0] / 2 and laur(C5)[2] == -laur(C5)[0] / 2
       and all(laur(it)[2] != -laur(it)[0] / 2 for it in (C2, C3, C4)))
report('rule holds for every part of the corrected d_j (R3, R2)', cor['R3']['gamma_rule'] and cor['R2']['gamma_rule'])

print('(c) mpmath Laurent extraction of the corrected d_j (closed forms, D = 4 +- 1e-20, 120 digits)')
mp.mp.dps = 120          # cot near its pole loses ~20 digits at eps = 1e-20
ep = mp.mpf('1e-20')
D = DV.D
for rep in ('R3', 'R2'):
    for nm in CI.S_NAMES:
        e = cor[rep]['parts'][nm]['tot']
        if e == 0:
            continue
        f = sp.lambdify(D, e, modules='mpmath')
        fp, fm = f(4 + ep), f(4 - ep)
        pole_num = ep * (fp - fm) / 2
        fin_num = (fp + fm) / 2
        P, Fin, Gm = cor[rep]['laurent'][nm]['tot']
        good = (abs(pole_num - mp.mpf(sp.Rational(P).p) / sp.Rational(P).q) < mp.mpf('1e-30')
                and abs(fin_num - (mp.mpf(sp.Rational(Fin).p) / sp.Rational(Fin).q
                                   + mp.mpf(sp.Rational(Gm).p) / sp.Rational(Gm).q * mp.euler)) < mp.mpf('1e-30'))
        report('%s %s: numeric pole %s, finite %s' % (rep, nm, mp.nstr(pole_num, 12), mp.nstr(fin_num, 12)), good)

print('(d) C (35), (39) = w8 x B (160), (164) closed forms (numerical, pole and finite incl. gamma)')
G_ = sp.gamma(D / 2) / ((D - 4) * (D - 3))
B160 = G_ * (-(D - 2) / (8 * (D - 1)**2))
B164 = G_ * (-(D - 2)**2 / (4 * (D - 1)**2))
for lab, bexpr, cexpr in (('d1', B160, -(D - 2) / (2 * (D - 4) * (D - 3) * (D - 1)) + sp.EulerGamma / 6),
                          ('d5', B164, -(D - 2)**2 / ((D - 4) * (D - 3) * (D - 1)) + sp.Rational(2, 3) * sp.EulerGamma)):
    fb = sp.lambdify(D, DV.W8 * bexpr, modules='mpmath')
    fc = sp.lambdify(D, cexpr, modules='mpmath')
    pb = ep * (fb(4 + ep) - fb(4 - ep)) / 2
    pc = ep * (fc(4 + ep) - fc(4 - ep)) / 2
    qb = (fb(4 + ep) + fb(4 - ep)) / 2
    qc = (fc(4 + ep) + fc(4 - ep)) / 2
    report('%s: w8 x B closed form vs printed C: pole %s / %s, finite %s / %s' % (
        lab, mp.nstr(pb, 10), mp.nstr(pc, 10), mp.nstr(qb, 12), mp.nstr(qc, 12)),
        abs(pb - pc) < mp.mpf('1e-30') and abs(qb - qc) < mp.mpf('1e-30'))

print('ALL CHECKS PASSED:', ok_all)
