"""check_engine.py -- self-tests of the G04 engine and the definition route for the cross part.

Paper B = arXiv:1704.05880v3.
Purpose / equations
  E0  the copied jet calculus: derivatives against sympy (D = 4) and Box of B (55) against the y-space form
      Box f(y) = H^2[(4y - y^2) f'' + D(2 - y) f'] (KW07 (I.93)), D = 4, 5.
  E1  the conformal vertex from the printed Lagrangian B (19) by sympy's euler_equations: reconstruction residual and
      equality with the printed (24)+(25): dS/dphi = -2 kappa~ phi (-d^2 h + d_mu d_nu h^{mu nu})  (D = 4, 5).
  E2  the kinetic vertex from the printed Lagrangian B (21): equality with kappa d_mu[(-h^{mu nu} + eta^{mu nu} h/2) d_nu phi]
      (D = 4, 5), i.e. coupling kappa (the printed (26)-(27) carry kappa~; ledger T18-1).
  E3  OFF SHELL, generic powers iDelta_A = y^qA, iDelta_B = y^qB, iDelta_C = y^qC, F = y^pF: the cross part of the
      definition (13) with both vertex orderings, contracted component by component with (40), (42)-(44),
      against kappa kappa~ x the twelve terms of B (104) with C1..C4 of (105), separately for the T^A, T^B, T^C parts
      (= the A terms 1, 2, 3A, 4A, 11, 12; the B terms 7-10; the C terms 3C, 4C).  D = 4 and 5, two points each.
      Also: each ordering alone, its x <-> x' asymmetry (A (29) has only one ordering, ledger T18-3), and the
      kappa~^2 variant (kinetic coupling kappa~ as printed in (26)-(27)).
Method   exact rationals; a, a' perfect squares so that (aa')^{3/2} is rational at D = 5.
Expected E0-E3 residuals exactly 0; definition = kappa kappa~ x (104) (ratio 1), = kappa~^2 x (104) only with the
         printed coupling; 3K alone != K3 alone.
Runtime  about 1 min.
"""
import time
from fractions import Fraction as Fr
import sympy as sp
import g04lib as L

T0 = time.time()
H = Fr(13, 10)
kt_of = lambda D: Fr(D - 2, 8 * (D - 1))


def sympy_point(D, pt):
    X = sp.symbols('t0:%d' % (2 * D))
    eta = sp.Rational(pt.eta.numerator, pt.eta.denominator) + X[0]
    etap = sp.Rational(pt.etap.numerator, pt.etap.denominator) + X[D]
    Hs = sp.Rational(H.numerator, H.denominator)
    a = -1 / (Hs * eta); ap = -1 / (Hs * etap)
    S = -(eta - etap) ** 2
    for i in range(1, D):
        S += (sp.Rational(pt.xs[i - 1].numerator, pt.xs[i - 1].denominator) + X[i]
              - sp.Rational(pt.xps[i - 1].numerator, pt.xps[i - 1].denominator) - X[D + i]) ** 2
    return X, a, ap, a * ap * Hs ** 2 * S


print('E0  copied jet calculus')
D = 4
pt = L.Point(D, H, 4, Fr(9, 4), (1, -Fr(1, 2), Fr(1, 3)), (Fr(1, 7), Fr(2, 5), -Fr(1, 4)), mode='bi')
Xs, as_, aps, ys = sympy_point(D, pt)
s = Fr(-3, 7)
J = pt.aap_pow(1) * pt.fy(pt.ders_power(s))
e = as_ * aps * (ys / sp.Rational(pt.y0.numerator, pt.y0.denominator)) ** sp.Rational(-3, 7)
worst = 0
for idx in ([0, D], [1, 1, D + 1], [0, 2, D, D + 3], [0, 0, D + 1, D + 1], [3, D + 2]):
    ex = e
    for i in idx:
        ex = sp.diff(ex, Xs[i])
    vs = sp.nsimplify(ex.subs({v: 0 for v in Xs}))
    vj = J.deriv(idx)
    worst = max(worst, abs(float(sp.Rational(vj.numerator, vj.denominator) - vs)))
print('    D = 4 bi-jet of (aa\') y^(-3/7): 5 derivative tests, max |jet - sympy| = %g' % worst)
for D in (4, 5):
    pu = L.Point(D, H, 4, Fr(9, 4), [Fr(1, 2)] * (D - 1), [Fr(-1, 3)] + [0] * (D - 2), mode='uni', N=6)
    eng = L.OpEngine(pu)
    f = L.PS.mono(s)
    ders = f.ders(pu.y0, s, 6)
    lhs = eng.on_ders(1, 0, ders)
    g = (L.ypoly(0, 4, -1) * f.d(2) + L.ypoly(2 * D, -D) * f.d(1)) * (H ** 2)
    print('    D = %d: Box y^s (jets, B (55)) - H^2[(4y-y^2)f\'\' + D(2-y)f\'] = %s' % (D, lhs - g.ders(pu.y0, s, 0)[0]))

print('E1  conformal vertex from B (19) (euler_equations)')
for D in (4, 5):
    kt = kt_of(D)
    terms, resid, EL, (X, phi, hf, eta, tr) = L.vertex_terms(D, 'C', kt)
    h = lambda a, b: hf[(min(a, b), max(a, b))]
    kts = sp.Rational(kt.numerator, kt.denominator)
    boxh = sum(eta[m] * sp.diff(tr, X[m], 2) for m in range(D))
    ddh = sum(eta[m] * eta[n] * sp.diff(h(m, n), X[m], X[n]) for m in range(D) for n in range(D))
    printed = -2 * kts * phi * (-boxh + ddh)
    print('    D = %d: %d terms, reconstruction residual %s, EL - printed (24)+(25) = %s'
          % (D, len(terms), resid, sp.expand(EL - printed)))

print('E2  kinetic vertex from B (21) (euler_equations)')
for D in (4, 5):
    terms, resid, EL, (X, phi, hf, eta, tr) = L.vertex_terms(D, 'K', 1)
    h = lambda a, b: hf[(min(a, b), max(a, b))]
    target = 0
    for m in range(D):
        for n in range(D):
            hup = eta[m] * eta[n] * h(m, n)
            etaup = eta[m] if m == n else 0
            target += sp.diff((-hup + sp.Rational(1, 2) * etaup * tr) * sp.diff(phi, X[n]), X[m])
    print('    D = %d: %d terms, reconstruction residual %s, EL - kappa d_mu[(-h^mn + eta^mn h/2) d_n phi] = %s'
          % (D, len(terms), resid, sp.expand(EL - target)))

print('E3  definition (13)+(19)+(21), both orderings, vs kappa kappa~ x B (104); generic powers, exact')
qA, qB, qC = Fr(-3, 11), Fr(8, 11), Fr(-14, 11)
PTS = {4: [(4, Fr(9, 4), (1, -Fr(1, 2), Fr(1, 3)), (Fr(1, 7), Fr(2, 5), -Fr(1, 4))),
           (Fr(1, 4), 9, (Fr(5, 2), Fr(7, 3), -1), (0, -Fr(1, 2), Fr(1, 5)))],
       5: [(4, Fr(9, 4), (1, -Fr(1, 2), Fr(1, 3), Fr(2, 3)), (Fr(1, 7), Fr(2, 5), -Fr(1, 4), 0)),
           (Fr(1, 4), 9, (Fr(5, 2), Fr(7, 3), -1, Fr(1, 2)), (0, -Fr(1, 2), Fr(1, 5), -1))]}
GROUP_I = {'A': ['1A', '2A', '3A', '4A', '7A'], 'B': ['B'], 'C': ['3C', '4C']}
allzero = True
for D in (4, 5):
    kt = kt_of(D)
    T = L.tensors(D)
    tC, _, _, _ = L.vertex_terms(D, 'C', kt)
    tK, _, _, _ = L.vertex_terms(D, 'K', 1)
    tKt, _, _, _ = L.vertex_terms(D, 'K', kt)       # printed coupling kappa~ at the kinetic vertex
    n0 = Fr(D, 2) - 1
    for pF in (Fr(-5, 7), 1 - Fr(D, 2)):
        for (a, ap, xs, xps) in PTS[D]:
            pb = L.Point(D, H, a, ap, xs, xps, mode='bi', caps=(3, 3))
            J = {I: pb.fy(pb.ders_power(q)) for I, q in (('A', qA), ('B', qB), ('C', qC))}
            G = pb.aap_pow(n0) * pb.fy(pb.ders_power(pF))
            ck = L.cross_kernel(D, tC, tK, T, J, G)
            ckt = L.cross_kernel(D, tC, tKt, T, J, G)
            tw = L.twelve_terms(D, J['A'], J['B'], J['C'], G)
            line = []
            for I in 'ABC':
                full = ck['3K'][I] + ck['K3'][I]
                br = sum(tw[l] for l in GROUP_I[I])
                diff = full - kt * br
                allzero &= (diff == 0)
                r_t2 = (ckt['3K'][I] + ckt['K3'][I]) / (kt * kt * br) if br != 0 else None
                line.append('%s: def - kk~(104) = %s, ratio def/[kk~ (104)] = %s, [k~ coupling]/[k~^2 (104)] = %s, '
                            '3K/K3 = %.6f' % (I, diff, full / (kt * br), r_t2, float(ck['3K'][I] / ck['K3'][I])))
            print('    D = %d, pF = %s, y0 = %s: ' % (D, pF, pb.y0))
            for l_ in line:
                print('        ' + l_)
print('    all T^A, T^B, T^C parts of definition - kappa kappa~ x (104) exactly 0: %s' % allzero)
print('runtime %.1f s' % (time.time() - T0))
