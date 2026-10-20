"""check_G11_direct.py -- G11 part (a): normalization and sign of the three 3-point formal expressions and of the
complete D = 4 nonlocal kernel, from the definition A (13) = B (13), with an engine written for G11.

Papers: A = arXiv:1409.7753v2 (A (13), (26)); B = arXiv:1704.05880v3 (B (13), (19), (21), (22), (28), (40)-(48)).

Purpose
  E0  B (42)-(44): T^A + T^B + T^C is the flat de Donder tensor (A (134)), D = 4.
  E1  Off shell (A -> A + y, C -> 1.01 C, so that no on-shell cancellation helps), three spacelike points:
         definition (13) [CC part]   = lambda_CC x printed A (26)  (printed prefactor -kappa~^2),
         definition (13) [KK part]   = lambda_KK x printed B (22)  (printed prefactor  kappa^2),
         definition (13) [cross]     = lambda_X  x printed B (28)  (printed prefactor  kappa~^2),
      exactly (difference identically zero, logarithm placeholders and the constant cA included).
      Ledger values: lambda_CC = 4 (T04-1), lambda_KK = 1 (T14), lambda_X = kappa/kappa~ = 12 at D = 4 (T18-1).
  E2  On shell (actual D = 4 propagators), P1-P3 (spacelike) and P4 (timelike):
         CC part = 0 (T08-1, G02);  KK part = T24 (1) closed form;  cross part = kappa kappa~ x T26 (1) closed form;
         each vertex ordering of the cross part is exactly one half (G04);
      the coefficients of ln y, ln(aa') and of the constant cA of iDelta_A vanish (the kernel is rational).
  E3  Total kernel K = CC + cross + KK in units kappa^2 N^2 (N = H^2/16pi^2), kappa~ = kappa/12, at P1-P3;
      this is the reference used by check_G11_assemblies.py.
Method  sympy differentiation of the explicit D = 4 functions in (eta, eta', u = x - x'), exact substitution at
        rational points (H = 3/2, x' = (1/7, -2/5, 3/11), a' = 6/5; same points as G03/G04).  Vertices from the
        linearized rescaled Lagrangian (g11lib docstring).  Units: kappa = 1, kernel / N^2.
Expected  E0: 0 bad components.  E1: lambda = 4, 1, 12 exactly at every point.  E2: all residuals exactly 0.
Runtime   a few seconds (single process).
"""
import time
import sympy as sp
import g11lib as L

T0 = time.time()
H = sp.Rational(3, 2)
XP = (sp.Rational(1, 7), -sp.Rational(2, 5), sp.Rational(3, 11))
AP = sp.Rational(6, 5)
POINTS = [('P1', sp.Rational(2), (sp.Rational(1, 2), -sp.Rational(1, 3), sp.Rational(2, 5))),
          ('P2', sp.Rational(1), (sp.Rational(1, 3), sp.Rational(1, 5), -sp.Rational(1, 4))),
          ('P3', sp.Rational(1, 3), (sp.Rational(2), -sp.Rational(3, 2), sp.Rational(5, 4)))]
P4 = ('P4(timelike)', sp.Rational(3), (sp.Rational(1, 10), sp.Rational(1, 12), -sp.Rational(1, 8)))
kt = sp.Rational(1, 12)          # kappa~ / kappa at D = 4


def etas(a):
    return -1 / (H * a), -1 / (H * AP)


print('G11 part (a): definition (13) versus printed formal expressions; direct D = 4 kernel')
print('H = %s, x\' = %s, a\' = %s; kappa = 1, kappa~ = %s; kernels in units N^2 = H^4/(4pi)^4' % (H, XP, AP, kt))
print()
print('E0: T^A + T^B + T^C = flat de Donder tensor at D = 4: bad components =', L.check_de_donder(4))
print()

# ---------------------------------------------------------------------------------------------- E1 off shell
print('E1: off shell (A -> A + y, C -> 1.01 C); exact differences  definition - lambda x printed')
eng = L.Engine4(H, deform='offshell')
E1_ok = True
for name, a, dx in POINTS:
    e0, ep0 = etas(a)
    eng.set_point(e0, ep0, dx)
    kcc = eng.K_CC(kt)
    a26 = eng.A26_printed(kt)
    kkk = eng.K_KK()
    b22 = eng.B22_printed()
    kx = sp.expand(eng.K_3K(kt) + eng.K_K3(kt))
    b28 = eng.B28_printed(kt)
    d1 = sp.expand(kcc - 4 * a26)
    d2 = sp.expand(kkk - 1 * b22)
    d3 = sp.expand(kx - 12 * b28)
    r0cc, _ = L.log_split(kcc)
    r0a, _ = L.log_split(a26)
    r0k, _ = L.log_split(kkk)
    r0b, _ = L.log_split(b22)
    r0x, _ = L.log_split(kx)
    r0p, _ = L.log_split(b28)
    ok = (d1 == 0 and d2 == 0 and d3 == 0)
    E1_ok = E1_ok and ok
    print('  %s  CC: def = %s  vs 4*A(26) -> diff %s | KK: def = %s vs B(22) -> diff %s | cross: def = %s vs 12*B(28) -> diff %s'
          % (name, sp.N(r0cc, 12), d1, sp.N(r0k, 12), d2, sp.N(r0x, 12), d3))
    if r0a != 0:
        print('      rational-part ratios: CC/A(26) = %s, KK/B(22) = %s, cross/B(28) = %s'
              % (r0cc / r0a, (r0k / r0b) if r0b != 0 else 'n/a', (r0x / r0p) if r0p != 0 else 'n/a'))
print('  E1 verdict: lambda_CC = 4, lambda_KK = 1, lambda_X = 12 exactly at all points:', E1_ok)
print('  (t = %.0f s)' % (time.time() - T0))
print()

# ---------------------------------------------------------------------------------------------- E2 on shell
print('E2: on shell (actual D = 4 propagators): exact comparison with the closed forms')
eng = L.Engine4(H)
E2_ok = True
TOT = {}
for name, a, dx in POINTS + [P4]:
    e0, ep0 = etas(a)
    eng.set_point(e0, ep0, dx)
    a0, ap0, y0 = eng.point_data()
    kcc = eng.K_CC(kt)
    k3k = eng.K_3K(kt)
    kk3 = eng.K_K3(kt)
    kkk = eng.K_KK()
    out = {}
    for lab, v in (('CC', kcc), ('3K', k3k), ('K3', kk3), ('KK', kkk)):
        r0, co = L.log_split(v)
        out[lab] = (r0, co)
    cl_kk = L.closed_KK(H, a0, ap0, y0)
    cl_x = kt * L.closed_X(H, a0, ap0, y0)
    logs_zero = all(all(c == 0 for c in out[lab][1].values()) for lab in out)
    res_cc = out['CC'][0]
    res_kk = L.exact(out['KK'][0] - cl_kk)
    res_x = L.exact(out['3K'][0] + out['K3'][0] - cl_x)
    half = L.exact(out['3K'][0] - out['K3'][0])
    ok = logs_zero and res_cc == 0 and res_kk == 0 and res_x == 0 and half == 0
    E2_ok = E2_ok and ok
    print('  %s: a = %s, a\' = %s, y = %s' % (name, a0, ap0, y0))
    print('     log/cA coefficients all zero: %s' % logs_zero)
    print('     CC   = %s' % res_cc)
    print('     KK   = %s   (closed form %s; residual %s)' % (sp.N(out['KK'][0], 15), sp.N(cl_kk, 15), res_kk))
    print('     X    = %s   (kappa kappa~ x closed form %s; residual %s); 3K - K3 = %s'
          % (sp.N(out['3K'][0] + out['K3'][0], 15), sp.N(cl_x, 15), res_x, half))
    if name != P4[0]:
        TOT[name] = out['CC'][0] + out['3K'][0] + out['K3'][0] + out['KK'][0]
print('  E2 verdict: CC = 0, KK = T24 (1), cross = kappa kappa~ T26 (1), 3K = K3, logs cancel:', E2_ok)
print('  (t = %.0f s)' % (time.time() - T0))
print()

print('E3: total nonlocal kernel K = CC + cross + KK, units kappa^2 N^2 (kappa~ = kappa/12)')
for name in TOT:
    print('  %s: K = %s = %s' % (name, L.exact(TOT[name]), sp.N(TOT[name], 20)))
print()
print('SUMMARY')
print('  E0 de Donder sum: ok' if L.check_de_donder(4) == 0 else '  E0 FAILED')
print('  E1 (formal prefactors, off shell): definition = 4 x A (26), 1 x B (22), (kappa/kappa~) x B (28):', E1_ok)
print('  E2 (on shell): CC = 0, KK and cross equal the T24/T26 closed forms with weights kappa^2 and kappa kappa~:', E2_ok)
print('  runtime %.0f s' % (time.time() - T0))
