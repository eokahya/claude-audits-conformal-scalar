"""check_06_direct_kernel.py -- T26 (sequential pass): the cross kernel of Paper B at D = 4, x != x', computed DIRECTLY from
the twelve terms of (104) in both vertex orderings, without Tables XXI-XXXI, without (138)-(147) and without any row or Total.
This is the representation-independent object that every correct Table X must reproduce pointwise.

Checks
  (0) calculus sanity: Box f(y) = (4y - y^2) f'' + 4 (2 - y) f';  Lap f(y) = p P f + s Q f   (canon.py).
  (1) direct kernel (canon.py, chain rule in (a, a', y)): normal part (D = 4 propagators A, B, C; the constant cA of A drops
      out) and logarithm part (k ln(aa')); total; it is purely of the p^2 type:
          -iM~^2_cross/(kappa kappa~) = H^8/(4pi)^4 (aa')^3 Phi_pp(y),  Phi_pp = -1536 (y + 4)/y^4,  Phi_ps = Phi_ss = 0.
  (2) explicit-coordinate brute force (eta, eta', three Cartesian components of Dx, H = 7/10, 30 digits, three points): the 24
      terms of (104) differentiated literally with sympy; normal and log parts against (1).  Numerical at sample points.
  (3) Table II: the corrected Table II (T19), (aa')(a^2+a'^2) H^2 Lap [16/x], equals the direct log part exactly; the printed
      Table II does not.
  (4) complete D = 4 coefficient functions of R2 (rows_D4.py): sum_X X[f_X] = direct normal part exactly; their singular parts
      equal T22's corrected R2 Totals at D = 4 (corrected_inputs.py) at every order; the only term outside the Totals format is
      f_zeta > -(32/3) ln y (units N^2) = -(1/24)(H^4/pi^4) ln y; its image is nonzero (so a table built from the Totals format
      alone misses it).
  (5) structure: leading canonical coefficients against T22's exact-D canonical form (Phi_pp > -D(D-2)^2(D-1)/2 y^-D
      - (D-2)^2(D-1)(D^2-8D+24)/16 y^(1-D)); flat-space limit (H -> 0 at fixed aa', Dx) equals the flat cross kernel
      -4 kappa kappa~ d^2(dG.dG) = -24 kappa kappa~/(pi^4 Dx^8) of T25; the covariantly normalized physical-frame kernel
      M^2_phys/(sqrt(-g) sqrt(-g')) = (aa')^{-4} aa' M~^2 depends on y only (de Sitter invariant).
Units: N = H^2/(16 pi^2); kernels in N^2 = H^4/(4pi)^4 per kappa kappa~.  Expected: every check True; printed Table II False.
Runtime: about 20 s.
"""
import time
import sympy as sp
import mpmath as mp
import canon as C
import rows_D4 as RD
import corrected_inputs as CI
import printed_inputs as PI

t0 = time.time()
x = PI.x
Y, u, v = C.Y, C.u, C.v

print('== (0) calculus sanity ==')
print('  Box f(y) = Bop f:', C.box_matches_Bop(), '   Lap f(y) = p P f + s Q f:', C.lap_matches_PQ())

print('\n== (1) direct kernel of B (104), both orderings, D = 4, x != x' + "'" + ' (units N^2 per kappa kappa~) ==')
nor, log = C.direct_kernel()
cn, cl = C.canonical(C.tidy(nor)), C.canonical(C.tidy(log))
print('  normal part :', C.canon_str(cn), '  antisym:', cn['anti'])
print('  constant cA of A drops out:', all(sp.diff(cn[k], C.cA) == 0 for k in ('pp', 'ps', 'ss')))
print('  log part    :', C.canon_str(cl), '  antisym:', cl['anti'])
tot = {k: sp.factor(sp.expand(cn[k] + cl[k])) for k in ('pp', 'ps', 'ss')}
print('  TOTAL       : Phi_pp = %s;  Phi_ps = %s;  Phi_ss = %s' % (tot['pp'], tot['ps'], tot['ss']))
print('  total = -1536 (y+4)/y^4 p^2 only:', sp.simplify(tot['pp'] + 1536*(Y + 4)/Y**4) == 0 and tot['ps'] == 0
      and tot['ss'] == 0)

print('\n== (2) explicit-coordinate brute force of the 24 terms of (104) (numerical at sample points) ==')
mp.mp.dps = 30
H = sp.Rational(7, 10)
t, tp = sp.symbols('t tp', negative=True)
xs = sp.symbols('x1:4', real=True)
a_, ap_ = -1/(H*t), -1/(H*tp)
yE = a_*ap_*H**2*(sum(c**2 for c in xs) - (t - tp)**2)
Phi = 4*a_*ap_/yE
A_n = 4/yE - 2*sp.log(yE/4) - 1
A_l = 2*(sp.log(a_) + sp.log(ap_))
B_ = 4/yE
d, dp = sp.diff, (lambda f, w: -sp.diff(f, w))
lapE = lambda f: sum(d(d(f, w), w) for w in xs)
C1, C2, C3, C4 = C.C1, C.C2, C.C3, C.C4


def brute(PA, PB, PC):
    T1A = 2*C1*sum(d(d(Phi, w)*lapE(PA), w) for w in xs)                      # 3K+K3 of I1 (C1)
    T2A = -C1*sum(d(d(Phi, w)*(d(PA, t, 2) + d(PA, tp, 2)), w) for w in xs)     # I2 (-C1)
    T7A = 0
    for wi in xs:
        for wj in xs:
            T7A += -C1*d(d(Phi, wj)*dp(dp(PA, wi), wj), wi) - C1*dp(dp(Phi, wj)*d(d(PA, wi), wj), wi)   # I7 (-C1)
    TB = 0
    for w in xs:                                                                 # I5, I6 (C1 each), both orderings
        TB += d(d(Phi, w)*d(dp(PB, w), tp), t) + d(dp(Phi, w)*d(d(PB, w), t), tp)
        TB += d(d(Phi, t)*d(dp(PB, w), tp), w) + dp(d(Phi, tp)*d(d(PB, w), t), w)
    TB = C1*TB
    T34 = lambda X: d(d(Phi, t)*lapE(X), t) + d(d(Phi, tp)*lapE(X), tp)        # I3
    T56 = lambda X: d(d(Phi, t)*d(X, tp, 2), t) + d(d(Phi, tp)*d(X, t, 2), tp)  # I4
    return T1A + T2A + T7A + TB - C2*T34(PA) + C3*T34(PC) + C4*T56(PA) - C4*T56(PC)


Kn, Kl = brute(A_n, B_, B_), brute(A_l, 0, 0)
worst = 0
for (tv, tpv, xv) in [((-13, 10), (-9, 10), ((4, 5), (1, 2), (3, 10))), ((-7, 10), (-8, 5), ((11, 10), (-2, 5), (9, 10))),
                      ((-21, 10), (-9, 5), ((1, 5), (3, 20), (-1, 4)))]:
    sub = {t: sp.Rational(*tv), tp: sp.Rational(*tpv)}
    sub.update({w: sp.Rational(*c) for w, c in zip(xs, xv)})
    av, apv, yv = [sp.nsimplify(e.subs(sub)) for e in (a_, ap_, yE)]
    p, s = av*apv, av**2 + apv**2
    pn = H**4*p*sum(cf*cn[k].subs(Y, yv) for k, cf in (('pp', p**2), ('ps', p*s), ('ss', s**2)))
    pl = H**4*p*sum(cf*cl[k].subs(Y, yv) for k, cf in (('pp', p**2), ('ps', p*s), ('ss', s**2)))
    vn, vl = sp.N(Kn.subs(sub), 30), sp.N(Kl.subs(sub), 30)
    rn, rl = abs((vn - pn)/pn), abs((vl - pl)/pl)
    worst = max(worst, rn, rl)
    print('  y = %-12s normal %-22s (canonical %-22s) log %-20s (canonical %-20s) rel. dev. %.1e, %.1e'
          % (sp.N(yv, 8), sp.N(vn, 14), sp.N(pn, 14), sp.N(vl, 12), sp.N(pl, 12), rn, rl))
print('  brute force agrees with the canonical forms (rel. dev. < 1e-25):', worst < 1e-25)

print('\n== (3) Table II versus the direct log part ==')
cT2 = C.canon_rows(CI.TABLE_II_CORR, x)
print('  corrected Table II (T19) =', C.canon_str(cT2), ' equal to direct log part:',
      C.is_zero_canon(C.canon_diff(cT2, cl)))
cT2p = C.canon_rows(PI.TABLE_II, x)
print('  printed Table II equal to direct log part:', C.is_zero_canon(C.canon_diff(cT2p, cl)))

print('\n== (4) complete D = 4 coefficient functions (R2 rows) versus the direct normal part ==')
OPS = {'alpha': [(1, 'p3', 2, 0)], 'beta1': [(1, 'p3', 1, 0)], 'beta2': [(1, 'p2s', 1, 0)], 'gamma1': [(1, 'p3', 0, 0)],
       'gamma2': [(1, 'p2s', 0, 0)], 'gamma3': [(2, 'p3', 0, 0), (1, 'p2s', 0, 0)], 'delta': [(1, 'p1s', 1, 1)],
       'eps1': [(1, 'p2', 0, 1)], 'eps2': [(1, 'p1s', 0, 1)], 'eps3': [(2, 'p2', 0, 1), (1, 'p1s', 0, 1)],
       'zeta': [(1, 'p1', 0, 2)]}


def canon_ops(fdict):
    tot = 0
    for X, fx in fdict.items():
        for (w, pref, nb, nl) in OPS[X]:
            g = fx
            for _ in range(nl):
                g = C.tidy(C.lap(g))
            for _ in range(nb):
                g = C.tidy(C.box(g))
            tot += w*C.PREF[pref]*g
    return C.canonical(tot)


f = {k: vv.subs(RD.Y, Y) for k, vv in RD.f_full_R2().items()}
for X, fx in f.items():
    print('  f_%-7s = %s' % (X, sp.collect(fx, [sp.log(Y), C.cA])))
print('  cA absent from every f_X:', all(not fx.has(C.cA) for fx in f.values()))
cf = canon_ops(f)
print('  sum_X X[f_X complete] equal to the direct normal part:', C.is_zero_canon(C.canon_diff(cf, cn)))
ok_tot = True
rem = {}
for X, fx in f.items():
    trunc, r_, co = RD.split(fx.subs(Y, RD.Y))
    rem[X] = r_.subs(RD.Y, Y)
    t_ = CI.TOTALS_R2_NOLOG[X]
    pred = 256*(CI.at4(t_['cp1'])/Y**5 + CI.at4(t_['c0'])/Y**4 + CI.at4(t_['c1'])/Y**3
                + (CI.at4(t_['c2']) + CI.G1G_4*CI.at4(t_['h0']))/Y**2 + t_['e']/Y)
    ok_tot = ok_tot and sp.simplify(trunc.subs(RD.Y, Y) - pred) == 0
print('  singular parts equal T22\'s corrected R2 Totals at D = 4 (all orders y^-5 .. y^-1):', ok_tot)
print('  terms outside the Totals format (units N^2):', {k: vv for k, vv in rem.items() if vv != 0})
print('  = -(1/24)(H^4/pi^4) ln y in f_zeta (the dropped logarithm, T26-2):',
      sp.simplify(rem['zeta'] - 256*CI.DROPPED_LOGS_R2['zeta']*sp.log(Y)) == 0 and
      all(vv == 0 for k, vv in rem.items() if k != 'zeta'))
cz = canon_ops({'zeta': rem['zeta']})
print('  image of zeta[-(32/3) ln y]:', C.canon_str(cz), '  nonzero:', not C.is_zero_canon(cz))

print('\n== (5) structure of the direct kernel ==')
Dd = sp.Symbol('D')
lead = {'y^-4': (-Dd*(Dd - 2)**2*(Dd - 1)/2).subs(Dd, 4)*256, 'y^-3': (-(Dd - 2)**2*(Dd - 1)*(Dd**2 - 8*Dd + 24)/16).subs(Dd, 4)*256}
ser = sp.expand(tot['pp'])
print('  T22 exact-D leading coefficients of Phi_pp at D = 4 (x256, units N^2):', lead,
      ' direct:', {'y^-4': ser.coeff(Y, -4), 'y^-3': ser.coeff(Y, -3)},
      ' agree:', lead['y^-4'] == ser.coeff(Y, -4) and lead['y^-3'] == ser.coeff(Y, -3))
Hs, P, Dx = sp.symbols('H p Dx', positive=True)
K = sp.expand(Hs**8*P*P**2*tot['pp'].subs(Y, P*Hs**2*Dx**2))
print('  kernel/(kappa kappa~) x (4pi)^4 at fixed p = aa\', Dx (conformal):', sp.factor(K))
flat = sp.limit(K, Hs, 0)
print('  flat limit H -> 0:', flat, ' ; T25 flat cross kernel -4 d^2(dG.dG) in the same units: ', -24*256/Dx**8,
      ' (p -> 1):', sp.simplify(flat.subs(P, 1) + 24*256/Dx**8) == 0)
phys_cov = sp.simplify((u*v)**-4*(u*v)*(u*v)**3*tot['pp'])
print('  physical frame, covariant normalization (aa\')^-4 x aa\' x (aa\')^3 Phi_pp =', phys_cov,
      ' depends on y only:', not phys_cov.has(u) and not phys_cov.has(v))
