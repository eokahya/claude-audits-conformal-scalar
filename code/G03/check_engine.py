"""check_engine.py -- self-tests of the G03 engine (g03lib.py).

Purpose / equations
  E1  jet derivatives (bi-jets, uni-jets) against plain sympy differentiation of explicit expressions in the
      conformal coordinates, D = 4 and D = 5, including (aa')^{D/2-1} and ln(aa').
  E2  the operators: Box of B (55) on a uni-jet against the y-space form Box f(y) = H^2[(4y-y^2) f'' + D(2-y) f']
      (KW07 (I.93)); Box^2, Lap^2, Lap Box, Box^3 against sympy differentiation (D = 4).
  E3  graviton tensors B (42)-(44): pair symmetries and the flat de Donder sum
      T^A + T^B + T^C = 2 eta_a(c eta_d)b - 2/(D-2) eta_ab eta_cd (D = 4, 5, 6).
  E4  the vertex from the printed Lagrangian B (21) by sympy's euler_equations: reconstruction residual and
      equality with kappa d_mu[(-h^{mu nu} + eta^{mu nu} h/2) d_nu phi] (D = 4, 5).
  E5  PS calculus: I is the inverse of d; formal derivative values.
  E6  the definition route (13)+(21) (component contraction) against the nine terms of B (62), off shell, with
      generic powers iDelta_A = y^qA, iDelta_B = y^qB, iDelta_C = y^qC, F = y^pF, at D = 4 and D = 5, exactly,
      separately for the T^A, T^B, T^C parts (= terms 1-4, 5-8, 9).  The second point pair of each D is
      timelike (y0 < 0); the identity is algebraic, so this is immaterial.  This is an independent re-check of T14's
      contraction (62)-(63).
Method   exact rationals; points with a, a' perfect squares (so (aa')^{3/2} is rational at D = 5).
Expected all residuals exactly 0.
Runtime  about 1-2 min (one process).
"""
import time
from fractions import Fraction as Fr
import sympy as sp
import g03lib as L

T0 = time.time()
H = Fr(13, 10)


def sympy_point(D, pt):
    X = sp.symbols('t0:%d' % (2 * D))
    eta = sp.Rational(pt.eta.numerator, pt.eta.denominator) + X[0]
    etap = sp.Rational(pt.etap.numerator, pt.etap.denominator) + X[D]
    Hs = sp.Rational(H.numerator, H.denominator)
    a = -1 / (Hs * eta); ap = -1 / (Hs * etap)
    S = -(eta - etap) ** 2
    for i in range(1, D):
        xi = sp.Rational(pt.xs[i - 1].numerator, pt.xs[i - 1].denominator) + X[i]
        xpi = sp.Rational(pt.xps[i - 1].numerator, pt.xps[i - 1].denominator) + X[D + i]
        S += (xi - xpi) ** 2
    y = a * ap * Hs ** 2 * S
    return X, a, ap, y


def at0(e, X):
    return sp.nsimplify(e.subs({x: 0 for x in X}))


print('E1  jet derivatives vs sympy')
for D, a, ap, xs, xps in ((4, 4, Fr(9, 4), (1, -Fr(1, 2), Fr(1, 3)), (Fr(1, 7), Fr(2, 5), -Fr(1, 4))),
                          (5, Fr(1, 4), 9, (Fr(3, 2), -1, Fr(1, 2), 2), (0, Fr(1, 3), -Fr(1, 5), Fr(1, 2)))):
    pt = L.Point(D, H, a, ap, xs, xps, mode='bi')
    n0 = Fr(D, 2) - 1
    X, as_, aps, y = sympy_point(D, pt)
    # test function: (aa')^{n0} y^-2 + ln(aa') y + 3 y^3
    s = -2
    Jf = pt.aap_pow(n0) * pt.fy([v * pt.y0 ** s for v in pt.ders_power(s)])
    Jf = Jf + pt.ln_aap_nc() * pt.fy([pt.y0, 1]) + pt.fy([3 * pt.y0 ** 3, 9 * pt.y0 ** 2, 18 * pt.y0, 18])
    l0 = sp.log(sp.Rational((pt.a * pt.ap).numerator, (pt.a * pt.ap).denominator))
    e = (as_ * aps) ** sp.Rational(n0.numerator, n0.denominator) * y ** s + (sp.log(as_ * aps) - l0) * y + 3 * y ** 3
    worst = 0
    tests = [[0, D], [0, 0, D, D], [1, D + 1], [1, 2, D + 1, D + 2], [0, 1, D, D + 2], [2, D + 1, D + 1], [0, 3 if D > 3 else 1, D + 3 if D > 3 else D + 1, D]]
    for idx in tests:
        ex = e
        for i in idx:
            ex = sp.diff(ex, X[i])
        v_s = at0(ex, X)
        v_j = Jf.deriv(idx)
        r = sp.Rational(v_j.numerator, v_j.denominator) - v_s
        worst = max(worst, abs(float(r)))
    print('    D = %d, bi-jet: %d derivative tests, max |jet - sympy| = %g' % (D, len(tests), worst))

print('E2  operators')
for D in (4, 5):
    pt = L.Point(D, H, 4, Fr(9, 4), [Fr(1, 2)] * (D - 1), [Fr(-1, 3)] + [0] * (D - 2), mode='uni', N=6)
    eng = L.OpEngine(pt)
    s = Fr(-3, 7)
    f = L.PS.mono(s)
    ders = f.ders(pt.y0, s, 6)
    box = eng.on_ders(1, 0, ders)
    # y-space formula (formal factor y0^s dropped on both sides)
    fp = f.d().ders(pt.y0, s, 0)[0]; fpp = f.d(2).ders(pt.y0, s, 0)[0]
    y0 = pt.y0
    formula = H ** 2 * ((4 * y0 - y0 ** 2) * fpp + D * (2 - y0) * fp)
    print('    D = %d: Box y^(-3/7) jet - H^2[(4y-y^2)f\'\'+D(2-y)f\'] = %s' % (D, box - formula))
# sympy comparison at D = 4 for the higher operators on f = ln(y/4)/y nilpotent pieces: use f = 1/y + y^2
D = 4
pt = L.Point(D, H, 4, Fr(9, 4), (1, -Fr(1, 2), Fr(1, 3)), (Fr(1, 7), Fr(2, 5), -Fr(1, 4)), mode='uni', N=6)
eng = L.OpEngine(pt)
Xs = sp.symbols('u0:4')
Hs = sp.Rational(13, 10)
eta = sp.Rational(pt.eta.numerator, pt.eta.denominator) + Xs[0]
etap = sp.Rational(pt.etap.numerator, pt.etap.denominator)
a_ = -1 / (Hs * eta); ap_ = -1 / (Hs * etap)
S = -(eta - etap) ** 2 + sum((sp.Rational(pt.xs[i].numerator, pt.xs[i].denominator) + Xs[i + 1]
                              - sp.Rational(pt.xps[i].numerator, pt.xps[i].denominator)) ** 2 for i in range(3))
yS = a_ * ap_ * Hs ** 2 * S
fS = 1 / yS + yS ** 2
lap = lambda e: sum(sp.diff(e, Xs[i], 2) for i in range(1, 4))
box = lambda e: -sp.diff(e, Xs[0], 2) / a_ ** 2 - 2 * Hs / a_ * sp.diff(e, Xs[0]) + lap(e) / a_ ** 2
y0 = pt.y0
ders = [1 / y0 + y0 ** 2, -1 / y0 ** 2 + 2 * y0, 2 / y0 ** 3 + 2, -6 / y0 ** 4, 24 / y0 ** 5, -120 / y0 ** 6, 720 / y0 ** 7]
for name, (nb, nl), opS in (('Box^2', (2, 0), lambda e: box(box(e))), ('Lap^2', (0, 2), lambda e: lap(lap(e))),
                            ('Lap Box', (1, 1), lambda e: box(lap(e))), ('Box^3', (3, 0), lambda e: box(box(box(e))))):
    vS = sp.nsimplify(opS(fS).subs({x: 0 for x in Xs}))
    vJ = eng.on_ders(nb, nl, ders)
    print('    D = 4: %-8s jet - sympy = %s' % (name, sp.Rational(vJ.numerator, vJ.denominator) - vS))

print('E3  tensors')
for D in (4, 5, 6):
    T = L.tensors(D)
    sym = all(T[I].get((a, b, c, d_), 0) == T[I].get((b, a, c, d_), 0) == T[I].get((c, d_, a, b), 0)
              for I in T for (a, b, c, d_) in list(T[I].keys()))
    eta = lambda a, b: (Fr(-1) if a == 0 else Fr(1)) if a == b else Fr(0)
    bad = 0
    import itertools
    for a, b, c, d_ in itertools.product(range(D), repeat=4):
        tot = sum(T[I].get((a, b, c, d_), 0) for I in T)
        ref = eta(a, c) * eta(d_, b) + eta(a, d_) * eta(c, b) - Fr(2, D - 2) * eta(a, b) * eta(c, d_)
        bad += (tot != ref)
    print('    D = %d: pair symmetries %s; components violating the flat de Donder sum: %d' % (D, sym, bad))

print('E4  vertex from B (21)')
for D in (4, 5):
    terms, resid = L.kinetic_vertex(D)
    Xv = sp.symbols('x0:%d' % D)
    phi = sp.Function('phi')(*Xv)
    hf = {(a, b): sp.Function('h%d%d' % (a, b))(*Xv) for a in range(D) for b in range(a, D)}
    h = lambda a, b: hf[(min(a, b), max(a, b))]
    eta = [(-1 if m == 0 else 1) for m in range(D)]
    tr = sum(eta[m] * h(m, m) for m in range(D))
    ref = 0
    for m in range(D):
        for n in range(D):
            Hmn = -eta[m] * eta[n] * h(m, n) + (sp.Rational(1, 2) * eta[m] * tr if m == n else 0)
            ref += sp.diff(Hmn * sp.diff(phi, Xv[n]), Xv[m])
    rec = 0
    for c, ab, al, be in terms:
        hh = hf[ab]
        for i in al:
            hh = sp.diff(hh, Xv[i])
        pp = phi
        for i in be:
            pp = sp.diff(pp, Xv[i])
        rec += sp.Rational(c.numerator, c.denominator) * hh * pp
    print('    D = %d: %d vertex terms; reconstruction residual %s; vertex - kappa d_mu[H^{mu nu} d_nu phi] = %s'
          % (D, len(terms), resid, sp.expand(rec - ref)))

print('E5  PS calculus')
f = L.PS({Fr(-3, 7): Fr(2), Fr(4, 7): Fr(-5, 3)})
print('    d(I(f)) - f = %s, I(d(f)) - f = %s' % ((f.I().d() - f).t, (f.d().I() - f).t))

print('E6  definition (13)+(21) vs the nine terms of (62), generic powers, off shell')
qA, qB, qC, pF = Fr(-3, 11), Fr(-4, 13), Fr(2, 9), Fr(-5, 7)
PTS = {4: [(4, Fr(9, 4), (1, -Fr(1, 2), Fr(1, 3)), (Fr(1, 7), Fr(2, 5), -Fr(1, 4))),
           (Fr(1, 4), 9, (2, Fr(1, 3), -1), (0, -Fr(1, 2), Fr(1, 5)))],
       5: [(4, Fr(9, 4), (1, -Fr(1, 2), Fr(1, 3), Fr(2, 3)), (Fr(1, 7), Fr(2, 5), -Fr(1, 4), 0)),
           (Fr(1, 4), 9, (2, Fr(1, 3), -1, Fr(1, 2)), (0, -Fr(1, 2), Fr(1, 5), -1))]}
for D in (4, 5):
    terms, _ = L.kinetic_vertex(D)
    T = L.tensors(D)
    c62 = L.C62(D)
    n0 = Fr(D, 2) - 1
    for (a, ap, xs, xps) in PTS[D]:
        pt = L.Point(D, H, a, ap, xs, xps, mode='bi')
        JA = pt.fy(pt.ders_power(qA)); JB = pt.fy(pt.ders_power(qB)); JC = pt.fy(pt.ders_power(qC))
        G = pt.aap_pow(n0) * pt.fy(pt.ders_power(pF))
        dk = L.direct_kernel(D, terms, T, {'A': JA, 'B': JB, 'C': JC}, G)
        t = L.nine_terms(D, JA, JB, JC, G)
        grpA = sum(c62[i] * t[i] for i in (1, 2, 3, 4))
        grpB = sum(c62[i] * t[i] for i in (5, 6, 7, 8))
        grpC = c62[9] * t[9]
        print('    D = %d, a = %s, a\' = %s, y0 = %s: T^A: (13)+(21) = %.6e, (62) terms 1-4 = %.6e, diff = %s'
              % (D, a, ap, pt.y0, float(dk['A']), float(grpA), dk['A'] - grpA))
        print('        T^B: (13)+(21) = %.6e, (62) terms 5-8 = %.6e, diff = %s;  T^C: %.6e vs term 9 %.6e, diff = %s'
              % (float(dk['B']), float(grpB), dk['B'] - grpB, float(dk['C']), float(grpC), dk['C'] - grpC))
print('runtime %.1f s' % (time.time() - T0))
