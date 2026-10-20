"""check_engine.py -- self-tests of the G02 machinery (g02lib.py).

Paper A = arXiv:1409.7753v2.  Equations used: (22) p. 4, (33), (44)-(50) pp. 5-6, (62) p. 8, (105)-(114) p. 13.

Tests
  E1  The vertex operator read off from the printed A (22) by sympy's Euler-Lagrange routine reconstructs
      delta S/delta phi exactly and equals -2 kappa_t R1 with R1 = -d^2 h + d_m d_n h^{mn} (typed by hand here).
  E2  Tensor factors A (44)-(46) at D = 4: pair symmetry T_{mn rs} = T_{rs mn}; T^A + T^B + T^C equals the flat
      de Donder tensor 2 eta_m(r eta_s)n - eta_mn eta_rs (D = 4).
  E3  "Actual D = 4 functions": the D -> 4 limit of the printed series A (48)-(50).  The pole terms of A(y)
      combine to -2 ln y + const; every summand of the n-series of A, B, C vanishes at D = 4 (symbolic n);
      F = (34) at D = 4 is 4N/y.
  E4  FieldOps Box against the pointwise part of A (105) at D = 4, Box f(y) = H^2[(4y - y^2) f'' + 4(2 - y) f'],
      for f = ln x/x, 1/x, 1/y^4, ln x; FieldOps Lap against Lap f(y) = aa'H^2 [4(y + u - 2) f'' + 6 f'] (u =
      (a^2 + a'^2)/(aa')); Box^3 (ln x/x), Lap Box (1/x) and Lap^2 (ln x) against the y-space forms; [Box, Lap] = 0.
  E5  FieldOps against plain sympy differentiation of the explicit expression (Box^2 of ln(y/4)/y at one point).
  E6  Localization lemma at D = 4, x != x': the nonlocal parts of (112), (113) and (A.114') equal 1/y^2, 1/y^3,
      1/y^4 exactly; the printed (114) and the 'used' form (T1 + T2 + T3) do not.
  E7  Side remark: the double-divergence term of (26) vanishes identically at D = 4 for x != x' (symbolic).
Expected: all residuals exactly 0 (E6: the last two nonzero).  Runtime: about 35 s (one process).
"""
import time
import sympy as sp
import g02lib as L

R = sp.Rational
T0 = time.time()
ok = True


def report(name, cond, extra=''):
    global ok
    ok = ok and bool(cond)
    print(('PASS ' if cond else 'FAIL ') + name + ('  ' + extra if extra else ''))


# ---------------------------------------------------------------- E1
terms, check = L.vertex_from_22()
X = sp.symbols('t x1 x2 x3', real=True)
eta = sp.diag(-1, 1, 1, 1)
# hand form of -2 R1 (kappa_t = 1): R1 = Lap h00 + sum_i (dt^2 - Lap + di^2) hii - 2 sum_i dt di h0i + 2 sum_{i<j} di dj hij
hand = {}
for i in (1, 2, 3):
    hand[((0, 0), (i, i))] = -2                       # Lap h00
    hand[((i, i), (0, 0))] = -2                       # dt^2 hii
    for j in (1, 2, 3):
        if j != i:
            hand[((i, i), (j, j))] = 2                # -Lap hii + di^2 hii -> -dj^2 hii (j != i), times -2
    hand[((0, i), (0, i))] = 4                        # -2 dt di h0i, times -2
    for j in range(i + 1, 4):
        hand[((i, j), (i, j))] = -4                   # 2 di dj hij, times -2
got = {(ab, mn): c for (ab, mn, c) in terms}
report('E1 vertex from (22): reconstruction residual', check == 0, 'residual = %s' % check)
report('E1 vertex from (22) equals -2 kappa_t R1 (18 terms)', got == hand, '%d terms' % len(got))

# ---------------------------------------------------------------- E2
sym = all(T(m, n, r, s) == T(r, s, m, n) for T in (L.TA, L.TB, L.TC)
          for m in range(4) for n in range(4) for r in range(4) for s in range(4))
report('E2 pair symmetry of T^A, T^B, T^C (D = 4)', sym)
flat = all(L.TA(m, n, r, s) + L.TB(m, n, r, s) + L.TC(m, n, r, s)
           == (eta[m, r]*eta[s, n] + eta[m, s]*eta[r, n]) - eta[m, n]*eta[r, s]
           for m in range(4) for n in range(4) for r in range(4) for s in range(4))
report('E2 T^A + T^B + T^C = flat de Donder tensor (D = 4)', flat)
report('E2 T_asym is NOT pair symmetric (control)', any(L.T_asym(m, n, r, s) != L.T_asym(r, s, m, n)
                                                         for m in range(4) for n in range(4) for r in range(4) for s in range(4)))

# ---------------------------------------------------------------- E3
D, y, n = sp.symbols('D y n', positive=True)
pole = sp.gamma(D/2 + 1)/(D/2 - 2)*(4/y)**(D/2 - 2) - sp.pi*sp.cot(sp.pi*D/2)*sp.gamma(D - 1)/sp.gamma(D/2)
eps = sp.Symbol('epsilon')
ser = sp.series(pole.subs(D, 4 + eps), eps, 0, 1).removeO()
ser = sp.simplify(sp.expand_log(ser, force=True))
dlog = sp.simplify(sp.diff(ser, y))
report('E3 A(y): pole terms of (48) -> -2 ln y + const at D = 4', sp.simplify(dlog + 2/y) == 0, 'd/dy of limit = %s' % dlog)
first = sp.gamma(D/2 - 1)*(4/y)**(D/2 - 1)
report('E3 F(y) = (34) and first term of A at D = 4: 4/y (units N)', sp.simplify(first.subs(D, 4) - 4/y) == 0)
sA = (1/n)*sp.gamma(n + D - 1)/sp.gamma(n + D/2)*(y/4)**n - 1/(n - D/2 + 2)*sp.gamma(n + D/2 + 1)/sp.gamma(n + 2)*(y/4)**(n - D/2 + 2)
sB = sp.gamma(n + D - 2)/sp.gamma(n + D/2)*(y/4)**n - sp.gamma(n + D/2)/sp.gamma(n + 2)*(y/4)**(n - D/2 + 2)
sC = (n + 1)*sp.gamma(n + D - 3)/sp.gamma(n + D/2)*(y/4)**n - (n - D/2 + 3)*sp.gamma(n + D/2 - 1)/sp.gamma(n + 2)*(y/4)**(n - D/2 + 2)
for nm, sm in (('A (48)', sA), ('B (49)', sB), ('C (50)', sC)):
    report('E3 summand of the series of %s vanishes at D = 4 (symbolic n)' % nm, sp.simplify(sp.gammasimp(sm.subs(D, 4))) == 0)

# ---------------------------------------------------------------- E4
F = L.FieldOps()
yy = sp.Symbol('yy', positive=True)
H = L.H
fy = {'lam': 4*sp.log(yy/4)/yy, 'om': 4/yy, 'iy4': yy**-4, 'lnx': sp.log(yy/4)}
Ly = lambda f: (4*yy - yy**2)*sp.diff(f, yy, 2) + 4*(2 - yy)*sp.diff(f, yy)          # Box = H^2 Ly on f(y), D = 4
My = lambda f, u: 4*(yy + u - 2)*sp.diff(f, yy, 2) + 6*sp.diff(f, yy)                # Lap = aa'H^2 My


def yspace_pair(f, y0):
    """Write f(y0) as P ln(y0/4) + Q exactly, for f linear in ln(yy/4)."""
    Ls = sp.Symbol('Ls')
    g = sp.expand(sp.expand_log(f, force=True)).subs(sp.log(yy), Ls + sp.log(4))
    g = sp.expand(g)
    P = sp.simplify(sp.diff(g, Ls).subs(yy, y0))
    Q = sp.simplify(g.subs(Ls, 0).subs(yy, y0))
    return P, Q


maxres = 0
for pname in L.POINTS:
    a, ap, y0, u0 = L.point_yu(pname)
    for g in ('lam', 'om', 'iy4', 'lnx'):
        P1, Q1 = F.pair_at(F.image(g, 1, 0), pname)
        P2, Q2 = yspace_pair(H**2*Ly(fy[g]), y0)
        P3, Q3 = F.pair_at(F.image(g, 0, 1), pname)
        P4, Q4 = yspace_pair(a*ap*H**2*My(fy[g], u0), y0)
        maxres = max(maxres, abs(P1 - P2), abs(Q1 - Q2), abs(P3 - P4), abs(Q3 - Q4))
report('E4 FieldOps Box and Lap vs the y-space forms (4 functions, 3 points)', maxres == 0, 'max |diff| = %s' % maxres)
maxres = 0
for pname in L.POINTS:
    a, ap, y0, u0 = L.point_yu(pname)
    P1, Q1 = F.pair_at(F.image('lam', 3, 0), pname)
    P2, Q2 = yspace_pair(H**6*Ly(Ly(Ly(fy['lam']))), y0)
    P3, Q3 = F.pair_at(F.image('om', 1, 1), pname)
    P4, Q4 = yspace_pair(a*ap*H**2*My(H**2*Ly(fy['om']), u0), y0)
    P5, Q5 = F.pair_at(F.image('lnx', 0, 2), pname)
    P6, Q6 = yspace_pair((a*ap*H**2)**2*My(My(fy['lnx'], u0), u0), y0)
    maxres = max(maxres, abs(P1 - P2), abs(Q1 - Q2), abs(P3 - P4), abs(Q3 - Q4), abs(P5 - P6), abs(Q5 - Q6))
report('E4 Box^3(ln x/x), Lap Box(1/x), Lap^2(ln x) vs y-space forms (3 points)', maxres == 0, 'max |diff| = %s' % maxres)
bl = F.box(F.lap(F.base['lam']))
lb = F.lap(F.box(F.base['lam']))
report('E4 [Box, Lap] = 0 on ln x/x (exact, as field elements)', (bl[0] - lb[0]) == 0 and (bl[1] - lb[1]) == 0)

# ---------------------------------------------------------------- E5
t, x1, x2, x3 = X
tp = -1/(H*L.APRIME)
xp = L.XPRIME_SPACE
a_ = -1/(H*t)
ap_ = -1/(H*tp)
Y = a_*ap_*H**2*((x1 - xp[0])**2 + (x2 - xp[1])**2 + (x3 - xp[2])**2 - (t - tp)**2)
g = sp.log(Y/4)*4/Y
box = lambda f: -H**2*t**2*sp.diff(f, t, 2) + 2*H**2*t*sp.diff(f, t) + H**2*t**2*sum(sp.diff(f, v, 2) for v in (x1, x2, x3))
b2 = box(box(g))
c = L.point_coords('P2')
val = b2.subs(dict(zip(X, c[:4])))
P, Q = F.pair_at(F.image('lam', 2, 0), 'P2')
a0, ap0, y0, u0 = L.point_yu('P2')
diff = sp.N(val - (P*sp.log(y0/4) + Q), 60)
report('E5 FieldOps Box^2(ln x/x) vs plain sympy differentiation (P2)', abs(diff) < 1e-45, '|diff| = %s' % sp.N(abs(diff), 3))

# ---------------------------------------------------------------- E6
def form_value(form, pname):
    P = sp.Integer(0)
    Q = sp.Integer(0)
    for (k, gname), cf in form.items():
        p0, q0 = F.pair_at(F.image(gname, k, 0), pname)
        P += cf*H**(-2*k)*p0
        Q += cf*H**(-2*k)*q0
    return P, Q


for pname in L.POINTS:
    a, ap, y0, u0 = L.point_yu(pname)
    r2 = form_value(L.NL2, pname)
    r1 = form_value(L.NL1, pname)
    r0 = form_value(L.NL0['A114p'], pname)
    ru = form_value(L.NL0['used'], pname)
    rp = form_value(L.NL0['printed'], pname)
    good = (r2 == (0, y0**-2)) and (r1 == (0, y0**-3)) and (r0 == (0, y0**-4))
    report('E6 %s: NL(112) = 1/y^2, NL(113) = 1/y^3, NL(A.114\') = 1/y^4 exactly' % pname, good)
    report('E6 %s: printed (114) and the used form differ from 1/y^4 (control)' % pname,
           rp != (0, y0**-4) and ru != (0, y0**-4),
           'printed - 1/y^4 = %s, used - 1/y^4 = %s' % (L.num(L.logval(rp[0], rp[1] - y0**-4, y0), 12),
                                                      L.num(L.logval(ru[0], ru[1] - y0**-4, y0), 12)))

# ---------------------------------------------------------------- E7
# Side remark of the notes: at D = 4 the double-divergence term d_m d_n d'_a d'_b i[^{mn} D^{ab}] of (26) vanishes
# identically for x != x'.  T^A part: 2 (D-4)/(D-3) Lap^2 A = 0 at D = 4; T^B + T^C parts with B = C = F = 4/y:
# -4 sum_i d0 di d0' di' F + (d0^2 + Lap)(d0'^2 + Lap') F = 0 (symbolic, all coordinates free).
tt, tq, z1, z2, z3, w1, w2, w3 = sp.symbols('tt tq z1 z2 z3 w1 w2 w3', real=True)
Yz = (1/(H**2*tt*tq))*H**2*((z1 - w1)**2 + (z2 - w2)**2 + (z3 - w3)**2 - (tt - tq)**2)
Fz = 4/Yz
lapz = lambda f: sum(sp.diff(f, v, 2) for v in (z1, z2, z3))
lapw = lambda f: sum(sp.diff(f, v, 2) for v in (w1, w2, w3))
tBC = (-4*sum(sp.diff(Fz, tt, v, tq, w) for v, w in ((z1, w1), (z2, w2), (z3, w3)))
       + (sp.diff(lapw(Fz) + sp.diff(Fz, tq, 2), tt, 2) + lapz(lapw(Fz) + sp.diff(Fz, tq, 2))))
report('E7 double-divergence term of (26) at D = 4: B + C parts cancel identically (A part has a factor D-4)',
       sp.simplify(sp.together(tBC)) == 0)

print('ALL PASS' if ok else 'SOME FAILED', ' runtime %.1f s' % (time.time() - T0))
