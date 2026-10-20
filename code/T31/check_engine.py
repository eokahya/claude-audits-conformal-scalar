"""check_engine.py -- independent evaluation of the key integrals S_K[f] (no printed Table IV-VII used).

Purpose
    Validate the exact engine engine_T31.py that T31 uses for the independent row evaluation:
      (1) the hand-written antiderivatives (differentiation test) and the exact s-integrals
          (mpmath quadrature, 30 digits);
      (2) the two routes for f = 1/x and ln x/x (paper identities (45)-(47) vs analytic continuation
          in the power x^lambda) agree exactly (series through a^-6 and numerically at a = 7, 50, 400);
      (3) an all-numerical master function F_K(lambda) built directly from the light-cone integral,
              S_K[x^lam] = -(Gamma(3/2)/(4 Gamma(-lam) Gamma(lam+5/2))) (a/4)^lam
                           * int_1^a da' a'^(K-2+lam) (1/a' - 1/a)^(3+2 lam),
          gives S_K[1/x] = F(-1), S_K[ln x/x] = F'(-1), S_K[ln x] = F'(0), S_K[ln^2 x] = F''(0)
          (mpmath quad + diff), compared with the exact engine at a = 50 and 400;
      (4) the prior KW08 engine (engine_kw08.py, copied) agrees for f = ln x, ln^2 x, K = 1..4;
      (5) for information only: engine vs the printed Tables IV-VII (owned by T30) and the first
          neglected order.
Equations checked
    Paper C (45)-(47), (49)-(53) as used in the key integrals; Tables IV-VII (information only).
Expected result
    all differences 0 (symbolic) or < 1e-20 (numerical); every printed Table IV-VII entry agrees.
Runtime: about 40 s.
"""
import sympy as sp
import mpmath as mp
import engine_T31 as E
import engine_kw08 as KW
import printed_inputs as PI

mp.mp.dps = 30
ok_all = True


def report(label, val, tol=None):
    global ok_all
    if tol is None:
        good = (sp.simplify(val) == 0)
    else:
        good = abs(val) < tol
    ok_all &= bool(good)
    print(f"  {label:70s} {'OK ' if good else 'FAIL'}  {val if tol is None else mp.nstr(val, 3)}")


print("(1a) antiderivatives of s^p ln(1-s): d/ds F - s^p ln(1-s)")
for p in range(-5, 4):
    F = E.antiderivative_ln1ms(p)
    report(f"p = {p}", sp.simplify(sp.expand_func(sp.diff(F, E.s) - E.s**p*sp.log(1 - E.s))))

print("(1b) exact s-integrals vs mpmath quadrature at a = 50")
aval = mp.mpf(50)
for p in range(-5, 4):
    for kind, g in (('1', lambda t: 1), ('lns', mp.log), ('ln1ms', lambda t: mp.log(1 - t))):
        ex = {'1': E.I1, 'lns': E.Ilns, 'ln1ms': E.Iln1ms}[kind](p)
        num = mp.quad(lambda t: t**p*g(t), [1/aval, mp.mpf(1)/2, 1])
        val = E.numeric(sp.sympify(ex), aval, 30)
        report(f"int s^{p} {kind}", val - num, mp.mpf(10)**-20)

print("(2) route 'box' (identities (45)-(47)) minus route 'power' (analytic continuation)")
for K in (1, 2, 3, 4):
    for f in ('1/x', 'lnx/x'):
        db = E.asym(E.S(K, f, 'box'), 6) - E.asym(E.S(K, f, 'power'), 6)
        report(f"K={K} {f:6s} series through a^-6", sp.simplify(db))
        for av in (7, 50, 400):
            d = E.numeric(E.S(K, f, 'box') - E.S(K, f, 'power'), av)
            report(f"K={K} {f:6s} exact, a={av}", d, mp.mpf(10)**-25)


def F_master(K, lam, aval):
    pref = -mp.gamma(mp.mpf(3)/2)*mp.rgamma(-lam)/(4*mp.gamma(lam + mp.mpf(5)/2))*(aval/4)**lam
    J = mp.quad(lambda ap: ap**(K - 2 + lam)*(1/ap - 1/aval)**(3 + 2*lam), [1, 2, 10, aval])
    return pref*J


print("(3) master function F_K(lambda) from the light-cone integral (mpmath) vs exact engine")
for av in (50, 400):
    aval = mp.mpf(av)
    for K in (2, 3, 4):
        vals = {
            '1/x': F_master(K, mp.mpf(-1), aval),
            'lnx/x': mp.diff(lambda l: F_master(K, l, aval), mp.mpf(-1)),
            'lnx': mp.diff(lambda l: F_master(K, l, aval), mp.mpf(0)),
            'ln2x': mp.diff(lambda l: F_master(K, l, aval), mp.mpf(0), 2),
        }
        for f, v in vals.items():
            d = v - E.numeric(E.S(K, f), aval, 30)
            report(f"a={av} K={K} {f:6s}", d, mp.mpf(10)**-12)

print("(4) prior KW08 engine (copied) vs engine_T31, f = ln x, ln^2 x")
for K in (1, 2, 3, 4):
    for f, ft in (('lnx', 'ln'), ('ln2x', 'ln2')):
        kw = sp.expand(KW.W(K, ft, order=6).subs(KW.La, E.La).subs(KW.a, E.a))
        mine = E.asym(E.S(K, f), 6)
        d = sp.simplify(E.truncate(kw, 3) - E.truncate(mine, 3))   # all powers down to a^-3
        report(f"K={K} {f}", d)

print("(5) information: engine vs printed Tables IV-VII (T30's targets) and first neglected order")
for K in (1, 2, 3, 4):
    for f in ('1/x', 'lnx/x', 'lnx', 'ln2x'):
        ser = E.asym(E.S(K, f), 6)
        n = PI.KEY_ORDER[K]
        mine = E.truncate(ser, n)
        printed = sp.expand(PI.KEY[(K, f)].subs(PI.La, E.La).subs(PI.a, E.a))
        nxt = sp.expand(E.truncate(ser, n + 1) - mine)
        d = sp.simplify(mine - printed)
        ok = (d == 0)
        ok_all &= ok
        print(f"  S_{K}[{f:5s}] printed-derived = {d}   next order: {nxt}   (printed {PI.KEY_REMAINDER[(K, f)]})")

print("ALL CHECKS PASSED" if ok_all else "SOME CHECK FAILED")
