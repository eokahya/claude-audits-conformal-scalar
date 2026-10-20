"""check_06_attribution.py -- sequential pass: where the Table IV discrepancies come from, and what is booking dependent.

Paper A = arXiv:1409.7753v2, Table IV (p. 16), (106), (113), (114) (p. 13), Tables IX-XIX (pp. 22-27).

Parts
  (A) Attribution of (printed Table IV) - (corrected Table IV) row by row to the ledger items T09-2, T07-1, T08-1
      (via derived.attribution()); check that the printed table equals the assembly of the PRINTED Totals with the
      'flipped' (114), i.e. that the assembly step itself contains no further error.
  (B) The mechanism of T09-2, in the representation {n: h_n} = sum_n B^n h_n (B = Box/H^2, D = 4, units 4^-D):
        T1 = -(1/12) B^3 L,  T2 = B^2 [L/3 - Z/12],  T3 = -L/3 + Z/6   (L = (4/y) ln(y/4), Z = 4/y);
        correct (106)x(113):  T1 + T2 + B T3;
        'flipped' (used for Table IV): T1 + T2 + T3, i.e. B not applied to the operator-free last group of (113);
        printed (114):  -(-T1 + T2 + T3), i.e. an overall minus sign pulled out with only the first term flipped.
  (C) The zeta redundancy (pointwise, functions of y, any D): with Lap f(y) = aa' H^2 (P + u Q) f,
        P = 4(y-2) d^2 + 2(D-1) d,  Q = 4 d^2,  u = (a^2+a'^2)/(aa'),
      zeta[f] = gamma1[P^2 f] + gamma2[Q P f] + eps2[Q f].  So a Lap^2 row can always be traded for gamma1, gamma2,
      eps2 rows at x != x': the row content of Table IV, and the 'zero Lap^2 row' check of the Discussion, depend on
      the decomposition.  Verified in explicit coordinates at D = 4 and D = 5 for f = y^(-7/3).
  (D) Booking V5 versus V5b (T08): the D = 4 V5b Totals equal the V5 Totals plus the image of the T07-1 change of f_eps1
      under eps1[g] = gamma1[4(y-2) g'' + 2(D-1) g'] + gamma2[4 g''] (T07 redundancy).  Row differences V5b - V5 are
      printed by derived.py; their operator sum vanishes pointwise (check_02 (c)).
Expected: (A) printed == flipped assembly in all 13 rows; T09-2 in rows 3, 4, 7, 8; T07-1 in rows 9, 10; T08-1 in rows
9, 13. (B) both mechanism identities exact. (C) residual 0 at both D. (D) residual 0.  Runtime: about 15 s.
"""
import sympy as sp
import printed_inputs as PI
import corrected_inputs as CI
import printed_targets as PT
import derived as DV

R = sp.Rational
x = DV.x
lx = sp.log(x)

print('== (A) attribution of printed - corrected (rows; units kappa~^2 H^4/(4pi)^4) ==')
att = DV.attribution()
for i, k in enumerate(DV.ROW_ORDER, 1):
    A = att[k]
    ok = sp.simplify(A['assembly_flipped'] - PT.TABLE_IV[k]) == 0
    pr_minus_corr = sp.simplify(PT.TABLE_IV[k] - A['corrected'])
    check = sp.simplify(pr_minus_corr + A['T09_2'] + A['T07_1'] + A['T08_1'])
    print(f'  row {i:2d} {PT.ROW_LABELS[k]:30s} printed==flipped assembly: {ok};  printed-corrected = {pr_minus_corr}'
          f'  = -(T09-2 {A["T09_2"]}) - (T07-1 {A["T07_1"]}) - (T08-1 {A["T08_1"]})  [check {check}]')

print('== (B) mechanism of T09-2 (units 4^-D; B = Box/H^2; functions of x = y/4) ==')
g = lx/x          # (4/y) ln(y/4) at D = 4
o = 1/x           # 4/y
T1 = {3: -R(1, 12)*g}
T2 = {2: R(1, 3)*g - R(1, 12)*o}
T3 = {0: -R(1, 3)*g + R(1, 6)*o}
BT3 = {1: T3[0]}


def add(*ds, signs=None):
    out = {}
    signs = signs or [1]*len(ds)
    for d, s in zip(ds, signs):
        for n, h in d.items():
            out[n] = sp.expand(out.get(n, 0) + s*h)
    return {n: h for n, h in out.items() if h != 0}


def eq(d1, d2):
    keys = set(d1) | set(d2)
    return all(sp.simplify(d1.get(n, 0) - d2.get(n, 0)) == 0 for n in keys)


vers = DV.nl0_versions(CI.CORRECTED_INPUTS)
scale = lambda d: {n: sp.expand(256*h) for n, h in d.items()}      # remove 4^-4
print('  correct (106)x(113) == T1 + T2 + B T3 :', eq(scale(vers['corrected']), add(T1, T2, BT3)))
print('  flipped (Table IV) == T1 + T2 + T3     :', eq(scale(vers['flipped']), add(T1, T2, T3)))
print('  printed (114)      == -(-T1 + T2 + T3) :', eq(scale(vers['printed']), add(T1, T2, T3, signs=[1, -1, -1])))

print('== (C) zeta redundancy: zeta[f] = gamma1[P^2 f] + gamma2[Q P f] + eps2[Q f], explicit coordinates ==')
for Dv in (4, 5):
    eta, etap, H = sp.symbols('eta etap H', real=True)
    X = sp.symbols('x1:%d' % Dv, real=True)
    a = -1/(H*eta)
    ap = -1/(H*etap)
    r2 = sum(xi**2 for xi in X)
    yy = a*ap*H**2*(r2 - (eta - etap)**2)
    yv = sp.Symbol('yv', positive=True)
    s = R(-7, 3)
    f = yv**s
    Pop = lambda h: sp.expand(4*(yv - 2)*sp.diff(h, yv, 2) + 2*(Dv - 1)*sp.diff(h, yv))
    Qop = lambda h: sp.expand(4*sp.diff(h, yv, 2))
    lapc = lambda F: sum(sp.diff(F, xi, 2) for xi in X)
    zeta = lapc(lapc(f.subs(yv, yy)))
    rhs = ((a*ap)**2*H**4*Pop(Pop(f)) + a*ap*(a**2 + ap**2)*H**4*Qop(Pop(f))).subs(yv, yy) \
        + (a**2 + ap**2)*H**2*lapc(Qop(f).subs(yv, yy))
    pt = {eta: R(-3, 4), etap: R(-11, 10), H: R(13, 10), **{xi: R(2*k + 3, 5) for k, xi in enumerate(X)}}
    lv, rv = sp.N(zeta.subs(pt), 40), sp.N(rhs.subs(pt), 40)
    print(f'  D = {Dv}: zeta[f] = {sp.N(lv, 15)},  gamma1[P^2 f] + gamma2[QPf] + eps2[Qf] = {sp.N(rv, 15)},'
          f'  rel. residual = {sp.N(abs(lv - rv)/abs(lv), 3)}')

print('== (D) booking V5 vs V5b at D = 4 (units H^4/pi^4) ==')
y = PI.y
D = PI.D
U4 = PI.U4


def fd4(tot):
    v = 0
    for k, p in (('p0', 4), ('p1', 3), ('p2', 2)):
        if tot[k] != 0:
            v += sp.nsimplify(sp.simplify((tot[k]/U4).subs(D, 4)))*y**(-p)
    if tot['inv'] != 0:
        v += sp.nsimplify(sp.simplify(tot['inv']/U4))/y
    return sp.expand(v)


dE = fd4(CI.TOTALS_V5['eps1']) - fd4(PI.TOTALS['eps1'])           # T07-1 change of f_eps1 (V5)
g1_img = sp.expand(4*(y - 2)*sp.diff(dE, y, 2) + 6*sp.diff(dE, y))
g2_img = sp.expand(4*sp.diff(dE, y, 2))
r1 = sp.simplify(fd4(CI.TOTALS_V5B['gamma1']) - fd4(PI.TOTALS['gamma1']) - g1_img)
r2 = sp.simplify(fd4(CI.TOTALS_V5B['gamma2']) - fd4(PI.TOTALS['gamma2']) - g2_img)
print('  T07-1 change of f_eps1 (V5):', dE)
print('  V5b gamma1 change - gamma1-image:', r1, ';  V5b gamma2 change - gamma2-image:', r2)
