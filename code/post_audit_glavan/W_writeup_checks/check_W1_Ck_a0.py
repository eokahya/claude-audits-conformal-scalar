"""check_W1_Ck_a0.py -- post-audit write-up check: the a0-dependence of the late-time constant C(k).

Purpose
    The audit's findings list (Sec. 8.4, from global test G12c) illustrates that the homogeneous constant C(k) of the
    late-time mode function depends on where the initial data are placed: at k = H it changes by -20.0 - 46.2i between
    a0 = 1.25 and a0 = 1.67.  G12c computed this with the flat-representation nonlocal source plus the paired constant
    S_tot only.  The complete corrected source of the mode equation (task E, check_E3_audit_vs_glavan.py, part D)
    also contains falling contact terms, R_hat = S_tot - (19i/3) x + (-10 ln a + c) x^2 with x = k/a, where the
    constant c belongs to the free H^2 Laplacian counterterm.  This script recomputes the a0-difference of C(k) with
    the complete source, for c = 0 and for the value c = -65/6 used in the task-E figure.  It changes no conclusion:
    the secular coefficient does not depend on a0 or on these terms (G12c, task E).
    Post-audit material: written after the audit, at the author's request; nothing in the audit is changed.

Equations
    Conformal-time mode equation (d_eta^2 + k^2) u~1 = Sigma, H = 1, eta = -1/a, memory from eta_i = -1 (a = 1),
    zero data at eta0 = -1/a0; F = u~1/u~0 = [e^{2ik eta} I_-(eta) - I_+(eta)]/(2ik), I_-+ = int e^{-+ik eta'} Sigma
    (task E, modesolve.py; the audit's route of code/G12/check_G12c_endtoend.py).
    Sources (units kappa^2 u0/(16 pi^2)): flat representation Sigma_flat (G12 E-route, via E_evolution/gmpw115.py);
    x^1 term -(19i/3)(k/a) U, i.e. Sigma = (19/3)(ik/eta) U, in closed form (modesolve.F_inv);
    x^2 ln a term Sigma = 10 k^2 ln(-eta) U; x^2 constant Sigma = c k^2 U; U = e^{-ik eta}.  S_tot = 0 here (the
    choice c3 = -1/(24 pi^2)); a nonzero S_tot adds S_tot ln a plus an a0-dependent constant in the same way in both
    versions.

Method
    The helpers of ../E_evolution (gmpw115.py, modesolve.py) are imported read-only, without writing bytecode.
    Quadrature as in E_evolution/make_figure.py: 16-point Gauss-Legendre per segment in tau = ln a (segments of 0.25
    e-folds up to N = 5, of 1 e-fold up to N = 25), integrals frozen beyond N = 25 (the integrands fall like 1/a and
    faster), F evaluated at N = 60.  The Gauss-Legendre nodes are computed with mpmath (no numpy).
    Checks: the flat-only differences reproduce the stored G12c values at k = 0.3, 1, 3 (read from
    ../../G12/expected_output/check_G12c_endtoend.txt), and the complete constant at a0 = 1.25, k = 1, c = -65/6
    reproduces the stored value of ../E_evolution/expected_output/make_figure.txt.

Expected result
    k = 1: flat only -20.0111 - 46.2404i (G12c); complete source -19.6133 - 47.4206i (c = 0) and
    -20.6738 - 48.3210i (c = -65/6).  Ends with 'W1: ALL CHECKS PASSED'.
Runtime: about 4 s.
"""
import os
import re
import sys
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
E_DIR = os.path.join(HERE, '..', 'E_evolution')
sys.path.insert(0, E_DIR)
import mpmath as mp            # noqa: E402
import gmpw115 as G            # noqa: E402
import modesolve as MS         # noqa: E402

t_start = time.time()
mp.mp.dps = 30
ok = True


def check(cond, msg):
    global ok
    print(('  [ok]   ' if cond else '  [FAIL] ') + msg)
    ok = ok and bool(cond)


def gauss_legendre(n):
    """nodes and weights of the n-point Gauss-Legendre rule on [-1, 1] (Newton iteration on P_n)"""
    xs, ws = [], []
    for i in range(1, n + 1):
        x = mp.cos(mp.pi*(i - mp.mpf(1)/4)/(n + mp.mpf(1)/2))
        for _ in range(100):
            p, q = mp.legendre(n, x), mp.legendre(n - 1, x)
            dp = n*(x*p - q)/(x**2 - 1)
            dx = p/dp
            x -= dx
            if abs(dx) < mp.mpf(10)**(-mp.mp.dps + 2):
                break
        p, q = mp.legendre(n, x), mp.legendre(n - 1, x)
        dp = n*(x*p - q)/(x**2 - 1)
        xs.append(x)
        ws.append(2/((1 - x**2)*dp**2))
    return xs, ws


GL_X, GL_W = gauss_legendre(16)
N_INT = mp.mpf(25)
N_END = mp.mpf(60)


def late_constant(sigma, kv, e0):
    """F(N = 60) for a bounded source sigma(eta), zero data at eta0 = e0, integrals frozen beyond N = 25"""
    n0 = -mp.log(-e0)
    edges = [n0]
    while edges[-1] < N_INT - mp.mpf('1e-12'):
        h = mp.mpf('0.25') if edges[-1] < 5 else mp.mpf(1)
        edges.append(min(edges[-1] + h, N_INT))
    i_m = mp.mpc(0)
    i_p = mp.mpc(0)
    for lo, hi in zip(edges[:-1], edges[1:]):
        half, mid = (hi - lo)/2, (hi + lo)/2
        for xg, wg in zip(GL_X, GL_W):
            tau = mid + half*xg
            ev = -mp.exp(-tau)
            s = sigma(ev)*mp.exp(-tau)*half*wg
            i_m += mp.expj(-kv*ev)*s
            i_p += mp.expj(kv*ev)*s
    ev = -mp.exp(-N_END)
    return (mp.expj(2*kv*ev)*i_m - i_p)/(2j*kv)


def constants(kv, e0):
    """late-time constants of the four source pieces (S_tot = 0)"""
    flat = late_constant(lambda e: G.sigma_flat_num(e, kv), kv, e0)
    x1 = mp.mpf(19)/3*MS.F_inv(-mp.exp(-N_END), kv, e0)
    x2ln = late_constant(lambda e: 10*kv**2*mp.log(-e)*mp.expj(-kv*e), kv, e0)
    x2c = late_constant(lambda e: kv**2*mp.expj(-kv*e), kv, e0)
    return flat, x1, x2ln, x2c


def stored_G12c():
    path = os.path.join(HERE, '..', '..', 'G12', 'expected_output', 'check_G12c_endtoend.txt')
    out = {}
    with open(path) as fh:
        for line in fh:
            m = re.search(r'k = ([0-9.]+): constant C\(a0 = 1\.25\) - C\(a0 = 1\.67\) = \(([-0-9.]+) ([-+]) ([0-9.]+)j\)',
                          line)
            if m:
                im = mp.mpf(m.group(4))*(1 if m.group(3) == '+' else -1)
                out[m.group(1)] = mp.mpc(mp.mpf(m.group(2)), im)
    return out


def stored_figure_constant():
    path = os.path.join(HERE, '..', 'E_evolution', 'expected_output', 'make_figure.txt')
    with open(path) as fh:
        for line in fh:
            m = re.search(r'late-time constant for delta_fin = 0 \(k = H, a0 = 1\.25\): C = \(([-0-9.]+) ([-+]) ([0-9.]+)j\)',
                          line)
            if m:
                im = mp.mpf(m.group(3))*(1 if m.group(2) == '+' else -1)
                return mp.mpc(mp.mpf(m.group(1)), im)
    return None


print('W1. a0-dependence of the late-time constant C(k) (post-audit write-up check)')
print('    units: H = 1; u~1/u~0 in kappa^2 H^2/(4 pi)^2 = G H^2/pi; S_tot = 0; memory from a = 1; data at a0')
print('    complete source (task E, check_E3 part D): R_hat = -(19i/3) x + (-10 ln a + c) x^2 on top of the flat source')
print()
g12 = stored_G12c()
check(len(g12) == 3, 'stored G12c differences read for k = 0.3, 1, 3')
E_A, E_B = mp.mpf('-0.8'), mp.mpf('-0.6')          # a0 = 1.25 and a0 = 1.667, as in G12c
results = {}
for kstr in ('0.3', '1.0', '3.0'):
    kv = mp.mpf(kstr)
    cA, cB = constants(kv, E_A), constants(kv, E_B)
    flat_d = cA[0] - cB[0]
    comp0 = [cA[0] + cA[1] + cA[2], cB[0] + cB[1] + cB[2]]
    comp65 = [comp0[0] - mp.mpf(65)/6*cA[3], comp0[1] - mp.mpf(65)/6*cB[3]]
    d0 = comp0[0] - comp0[1]
    d65 = comp65[0] - comp65[1]
    results[kstr] = (flat_d, d0, d65, comp65[0])
    print(f'   k/H = {kstr}:')
    print(f'     flat representation + paired constant (G12c):  C(1.25) - C(1.667) = {mp.nstr(flat_d, 9)}')
    check(abs(flat_d - g12[kstr]) < mp.mpf('2e-6'), f'k = {kstr}: reproduces the stored G12c value {mp.nstr(g12[kstr], 10)}')
    print(f'     complete source, c = 0:                         C(1.25) - C(1.667) = {mp.nstr(d0, 9)}')
    print(f'     complete source, c = -65/6:                     C(1.25) - C(1.667) = {mp.nstr(d65, 9)}')
    print(f'     contact terms change the difference by {mp.nstr(d0 - flat_d, 6)} (c = 0) and {mp.nstr(d65 - flat_d, 6)} (c = -65/6)')
figC = stored_figure_constant()
check(figC is not None and abs(results['1.0'][3] - figC) < mp.mpf('2e-4'),
      f'k = 1, a0 = 1.25, c = -65/6: complete constant {mp.nstr(results["1.0"][3], 8)} = stored make_figure value {mp.nstr(figC, 8)}')
print()
print('   => The example of the findings list (Sec. 8.4; G12c), -20.0 - 46.2i at k = H, is the a0-dependence of the')
print('      flat-representation part with the paired constant.  With the falling contact terms of the complete source it is')
print(f'      {mp.nstr(results["1.0"][1], 3)} (c = 0) or {mp.nstr(results["1.0"][2], 3)} (c = -65/6).  The statement that C(k) depends on a0,')
print('      and every secular coefficient, are unchanged.')
print()
print('W1: ALL CHECKS PASSED' if ok else 'W1: SOME CHECKS FAILED')
print(f'runtime {time.time() - t_start:.1f} s', file=sys.stderr)
sys.exit(0 if ok else 1)
