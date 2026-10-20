"""check_late_time.py -- key check 5 (Paper C): no secular growth; the only ln a comes from the local c3 term.

Paper C = S. Boran, E. O. Kahya, S. Park, Phys. Rev. D 96, 105003 (2017), arXiv:1708.01831; Erratum PRD 98, 029903(E).
Findings S41-S43 (tasks T31-T33, global test G12).

Mode equation (rescaled frame, derived operator of key check 4, H = 1, kappa^2 counted once):
    [d_t^2 + H d_t + k^2/a^2] u~1 = R,    R = -a^-2 int d eta' u~0(eta') int d^3x' M~^2_ret(x;x') e^{ik.(x'-x)},
with the Schwinger-Keldysh kernel M~^2_ret = M~^2_{++} + M~^2_{+-}.  As in C (54) we take k -> 0 in the source.
R is quoted in units kappa^2 u~0(0,k) H^4/(4pi)^2, and a = 1 at the initial time eta_i = -1.
(1) Nonlocal part.  The audit's corrected kernel (T27, T28; tested pointwise in G02-G04, G11) is, for x != x',
      -i M~^2_nl = -(kappa^2 H^2/(4pi)^4) [c3/s^3 + c4p eta eta'/s^4 + c4d (eta - eta')^2/s^4],   s = Dx^2,
    kinetic (c3, c4p, c4d) = (384, 0, 1920); cross (128, 512, 0) with its weight 1/12; CC-CC 0 (key check 1).  Its H^0
    part -2 kappa^2/(pi^4 aa' Dx^8) is the flat kernel of key check 3.  We use the flat representation
      1/s^2 = -(1/4) d^2[ln(mu^2 s)/s],  1/s^3 = (1/8) d^2(1/s^2),  1/s^4 = (1/24) d^2(1/s^3)   (d^2 acts on x);
    other representations differ by contact (local) terms.  At k = 0 the SK difference integrates to
      int d^3x' i[ln(mu^2 s_{++})/s_{++} - ln(mu^2 s_{+-})/s_{+-}] = 4 pi^2 theta(Delta) Lam(Delta),
      Lam(Delta) = int_0^Delta dr ln(mu^2 (Delta^2 - r^2)) = Delta [ln(4 mu^2) + ln Delta^2 - 2],   Delta = eta - eta'
    (inside the light cone the two logarithms differ by 2 pi i; write ln(mu^2 s)/s = d/ds[ln^2(mu^2 s)/2] and integrate
    by parts in r).  Since d^2 -> -P with P = d^2/d eta^2, this gives R = (eta^2/16) S with
      S = -(c3/8) P^2 J[1] + (c4p/192) eta P^3 J[eta'] + (c4d/192) [eta^2 P^3 J[1] - 2 eta P^3 J[eta'] + P^3 J[eta'^2]],
      J[g](eta) = int_{eta_i}^{eta} d eta' g(eta') Lam(eta - eta').
    Integration by parts: P^n J[g] = J[P^n g] + sum_{j<n} P^{n-1-j} beta[P^j g], beta[h] = h(eta_i) Lam'(eta - eta_i)
    + h'(eta_i) Lam(eta - eta_i).  Here P^n g = 0, so R is made of INITIAL-TIME terms only, multiplied by eta^2 = 1/a^2.
(2) Local part.  Of the counterterm structures (the 4-point term is of the H^4 a^2 type), only H^4 a^2 delta^4 gives a
    non-falling source.  Its total coefficient s0 = (4pi)^2 c3 + 2/3 (audit: T28, G09, T33; c3 is a free finite
    counterterm) gives u~1 = s0 ln a: a de Sitter mass shift.
(3) Printed.  Paper C's own Totals of Tables VIII-X are an a ln a source; they give the growth of C (56).
Limits: k -> 0 in the source as in (54) (T33: exact for every non-falling term at every k); the split of 2/3 among the
sectors was not re-derived independently; gauge dependence was not studied.
Audit code: ../T31/, ../T32/check_56_58.py, ../T33/flat_rep.py, ../G12/.   Runtime: about 1 s (sympy, mpmath).
Each output line states a claim of the audit; PASS means that this script reproduces it.
"""
import sympy as sp
import mpmath as mp

R_ = sp.Rational
eta, etap, Dl, ell = sp.symbols('eta etap Delta ell')   # ell = ln(4 mu^2)
a, s, mu = sp.symbols('a s mu', positive=True)
ETA_I = -1
ok_all = True

def report(ok, text):
    global ok_all
    ok_all = ok_all and bool(ok)
    print(('PASS  ' if ok else 'FAIL  ') + text)

# (1a) the flat representation is the right function at x != x' (radial form of d^2 in D = 4: 4 s f'' + 8 f')
rad = lambda f: 4*s*sp.diff(f, s, 2) + 8*sp.diff(f, s)
report(sp.simplify(-rad(sp.log(mu**2*s)/s)/4 - s**-2) == 0 and sp.simplify(rad(s**-2)/8 - s**-3) == 0
       and sp.simplify(rad(s**-3)/24 - s**-4) == 0,
       '(1) the flat representation equals 1/s^2, 1/s^3, 1/s^4 at x != x\'')
# (1b) the closed form of Lam against quadrature
Lam = Dl*(ell + sp.log(Dl**2) - 2)
mp.mp.dps = 25
quad = mp.mpf('0.7')*mp.quad(lambda x: mp.log(mp.mpf('0.81')*mp.mpf('0.49')*(1 - x**2)), [0, 1])   # r = 0.7 x
closed = sp.N(Lam.subs({Dl: R_(7, 10), ell: sp.log(4*R_(81, 100))}), 25)
report(abs(quad - mp.mpf(str(closed))) < 1e-20,
       f'(1) Lam(0.7) at mu = 0.9: quadrature {mp.nstr(quad, 15)} = closed form')

# (1c) the source, built from initial-time boundary terms only
def beta_P(h, n):
    """P^n beta[h], as a function of eta (P = d^2/d eta^2 = d^2/d Delta^2)."""
    b = h.subs(etap, ETA_I)*sp.diff(Lam, Dl) + sp.diff(h, etap).subs(etap, ETA_I)*Lam
    return (sp.diff(b, Dl, 2*n) if n else b).subs(Dl, eta - ETA_I)

def PnJ(g, n):
    gs = [sp.sympify(g)]
    for _ in range(n):
        gs.append(sp.diff(gs[-1], etap, 2))
    assert gs[n] == 0                                 # P^n g = 0: no bulk integral is left
    return sum(beta_P(gs[j], n - 1 - j) for j in range(n))

def source(c3, c4p, c4d):
    S = (-R_(c3, 8)*PnJ(1, 2) + R_(c4p, 192)*eta*PnJ(etap, 3)
         + R_(c4d, 192)*(eta**2*PnJ(1, 3) - 2*eta*PnJ(etap, 3) + PnJ(etap**2, 3)))
    return sp.factor(sp.simplify((eta**2*S/16).subs(eta, -1/a)))

Rk, Rx = source(384, 0, 1920), source(128, 512, 0)
print(f'   kinetic: R = {Rk};   cross: R = {Rx}')
report(sp.simplify(Rk + 9/(a - 1)**2) == 0 and sp.simplify(Rx - 2*(3*a**2 - 10*a + 4)/(3*(a - 1)**4)) == 0,
       '(1) exactly, for all a: R_kin = -9/(a-1)^2, R_cross = 2(3a^2-10a+4)/(3(a-1)^4); mu drops out')
ser = sp.series(Rk + Rx, a, sp.oo, 4).removeO()
print(f'   large a: R_nl = {ser} + O(a^-4)')
report(sp.limit(a**2*(Rk + Rx), a, sp.oo) == -7 and sp.limit(Rk + Rx, a, sp.oo) == 0,
       '(1) flat representation: no a ln a, a, ln a or constant term; the corrected nonlocal source falls like -7/a^2')
O1 = lambda f: a**2*sp.diff(f, a, 2) + 2*a*sp.diff(f, a)     # d_t^2 + H d_t with d_t = a d/da (H = 1)
report(sp.simplify(O1(-R_(7, 2)/a**2) + 7/a**2) == 0, '(1) its response u~1 = -7/(2a^2) + ... falls too; u_CC = u~/a '
       'keeps redshifting like the tree mode 1/a')

# (2) the local terms acting on the tree mode u~0 = exp(-ik eta)/sqrt(2k):  R = kappa^2 c a^-2 O u~0  (H symbolic)
H, k = sp.symbols('H k', positive=True)
et = sp.Symbol('eta', negative=True)
aa = -1/(H*et)
u0 = sp.exp(-sp.I*k*et)/sp.sqrt(2*k)
box = lambda f: -sp.diff(f, et, 2)/aa**2 - 2*H/aa*sp.diff(f, et) - k**2/aa**2*f      # de Sitter Box on f e^{ik.x}
LOCAL = {'c1: a^2 Box^2 + 2H^2 a^2 Box + 4H a d_0 Box': lambda f: aa**2*box(box(f)) + 2*H**2*aa**2*box(f)
         + 4*H*aa*sp.diff(box(f), et),
         'c2: H^2 d^2 (flat)': lambda f: H**2*(-sp.diff(f, et, 2) - k**2*f),
         'c3 and 4-point: H^4 a^2': lambda f: H**4*aa**2*f,
         'c4: H^2 nabla^2': lambda f: -k**2*H**2*f}
late = {}
for name, op in LOCAL.items():
    val = sp.simplify(sp.simplify(op(u0)/aa**2/u0).subs(et, -1/(H*a)))      # written with a = -1/(H eta)
    late[name] = sp.limit(val, a, sp.oo)
    print(f'   {name:46s}: a^-2 O u~0 / u~0 = {val}')
report([v == 0 for v in late.values()] == [True, True, False, True],
       '(2) only the mass structure H^4 a^2 delta^4 gives a non-falling (constant) source')
c3, G = sp.symbols('c3 G', real=True)
s0 = (4*sp.pi)**2*c3 + R_(2, 3)                       # total constant source, units kappa^2 u~0 H^4/(4pi)^2
kap2_u1 = (16*sp.pi*G)*H**2/(4*sp.pi)**2*s0           # kappa^2 u~1/u~0 per ln a, with u~1 = s0 ln a/H^2 (key check 4)
ok = sp.simplify(kap2_u1 - G*H**2/sp.pi*(16*sp.pi**2*c3 + R_(2, 3))) == 0 and s0.subs(c3, -1/(24*sp.pi**2)) == 0
report(ok, '(2) with the audit\'s total s0 = (4pi)^2 c3 + 2/3 (an input here): u_CC -> (2k)^-1/2 [1/a + (G H^2/pi)'
       ' (16 pi^2 c3 + 2/3) ln(a)/a]; it vanishes for c3 = -1/(24 pi^2) (no induced mass)')
p, m2 = sp.symbols('p m2', positive=True)              # resummation: u~ ~ a^p with p^2 + p = m2 = kappa^2 H^2 C
report(sp.series(sp.solve(p**2 + p - m2, p)[0], m2, 0, 2).removeO() == m2,
       '(2) u~ = a^(nu - 1/2), nu = sqrt(1/4 + kappa^2 H^2 C): the ln a is the first term of a power law (mass shift)')

# (3) the printed late-time source: the "Total" rows of C Tables VIII, IX, X (arXiv v3), as (coefficient of a ln a,
#     coefficient of a) in units u~0(0,k) H^4/(4pi)^2, with the weights 1, 1, 1/12 that C (56) applies (K13)
L = sp.log(a)
TOT = {'VIII': (R_(-1, 40), R_(9, 80)), 'IX': (R_(-2, 3), R_(51, 2)), 'X': (R_(-352), R_(1834))}
W = {'VIII': 1, 'IX': 1, 'X': R_(1, 12)}
A = sum(W[t]*TOT[t][0] for t in TOT)
B = sum(W[t]*TOT[t][1] for t in TOT)
u_printed = A*(a*L - a)/4 + B*a/4                     # C's rules (31), (28) for its operator d_t^2 + 3H d_t
u_derived = A*(a*L/2 - 3*a/4) + B*a/2                 # correct rules for d_t^2 + H d_t (key check 4)
print(f'   printed source R = a [({A}) ln a + {B}]')
print(f'   u~1 = {sp.expand(u_printed)} (C\'s rules),  {sp.expand(u_derived)} (derived operator)')
report(sp.expand(u_printed/16 - (-R_(3603, 2**9*15)*a*L + R_(50033, 2**10*15)*a)) == 0,
       '(3) in units kappa^2 H^2/pi^2 this is the bracket of C (56) [-3603/(2^9 15) a ln a + 50033/(2^10 15) a] '
       '(C prints the opposite overall sign, T32-1)')
report(A != 0 and sp.expand(u_derived).coeff(a*L) != 0, '(3) printed tables: u~1 grows like a ln a with either '
       'operator, so u_CC = u~/a would not redshift; the corrected source has no such term (part 1)')
print('ALL CHECKS PASS' if ok_all else 'NOT ALL CHECKS PASS')
