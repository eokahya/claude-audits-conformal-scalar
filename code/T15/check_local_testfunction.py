"""check_local_testfunction.py -- test-function check of the LOCAL logarithm terms (T15).

Purpose
    Check the delta-function (local) parts of the logarithm contributions of Paper B (B.62),
    terms 1-4, by letting the kernels act on a test function.  The local parts come from
    d_0 d'_0 i Delta_cf = i delta^D - Lap i Delta_cf (flat propagator equation) inside
        W  = d_0 d'_0 [L d_0 d'_0 G]  ->  i { d_0 d'_0[L delta] - L Lap delta }
        V3, V4                        ->  -i L Lap delta   (each)
    with L = ln(aa').  The claim (notes, eq. (T15.loc)) is, in the KERNEL convention
    ("L O delta" = kernel L(eta,eta') O_x delta^D(x-x')):
        d_0 d'_0[L delta] = -L d_0^2 delta + H^2 a^2 delta
                          = L [a^2 Box + (D-2) H a d_0 - Lap] delta + H^2 a^2 delta     (by (B.55))
    and in the coincident-left (CL) convention (2 ln a placed left of the operator):
        d_0 d'_0[L delta] acting on h  =  -2 ln(a) d_0^2 h - 2 H a d_0 h .
    Totals (units i kappa^2 k, D = 4, kernel):  L[3a^2Box + 6Ha d_0 - 4 Lap] + 3H^2a^2.
    The printed local part of (B.72), L[3a^2Box + 6Ha d_0 - 6H^2a^2 - Lap], is tested in both
    conventions and must FAIL.

Method
    Test function h(eta', x') = h_t(eta') exp(i q.x'); then Lap -> -q^2 and every kernel
    reduces to a distribution in time.  delta(eta - eta') is replaced by a Gaussian of width
    eps; the kernel acts by mpmath quadrature (30 digits); eps = 1e-2, 1e-3, 1e-4 shows the
    convergence (the difference to the claimed limit falls like eps^2).
    Part (b) checks the algebra -d_0^2 = a^2 Box + (D-2) H a d_0 - Lap from (B.55) with
    symbolic D.

Expected result
    (a) |difference| -> 0 like eps^2 for the kernel and CL forms of the derived result;
        O(1) differences for the printed (72) local part in both conventions.
    (b) True.

Runtime  ~1 s.
"""
import sympy as sp
import mpmath as mp

mp.mp.dps = 30
H = sp.Rational(4, 5)
q2 = sp.Rational(7, 10)          # q^2
eta0 = sp.Rational(-13, 10)      # evaluation time
e, ep, eps = sp.symbols('eta etap epsilon')
a = lambda t: -1 / (H * t)
L = sp.log(a(e)) + sp.log(a(ep))
l0 = sp.log(a(e))
ht = sp.exp(-(ep + 1)**2) * (1 + ep / 3)          # test function in time
htx = ht.subs(ep, e)
dlt = sp.exp(-(e - ep)**2 / (2 * eps**2)) / sp.sqrt(2 * sp.pi * eps**2)   # nascent delta(eta - eta')


def act(kernel, epsv):
    """int d eta' kernel(eta, eta') h_t(eta') at eta = eta0 for width epsv."""
    f = sp.lambdify(ep, (kernel * ht).subs({eps: epsv, e: eta0}), 'mpmath')
    w = 12 * epsv
    return mp.quad(f, [eta0 - w, eta0, eta0 + w])


d0 = lambda f: sp.diff(f, e)
d0p = lambda f: sp.diff(f, ep)
# exact kernel of the local part of W/(i):  d0 d0'[L delta] - L Lap delta,   Lap -> -q^2
K_W = d0(d0p(L * dlt)) + q2 * L * dlt
K_V3 = q2 * L * dlt                    # -L Lap delta  ->  +q^2 L delta   (per V3, V4)
# derived, kernel convention:  L[-d0^2 delta] + H^2 a^2 delta  - L Lap delta
K_W_der_kernel = -L * d0(d0(dlt)) + H**2 * a(e)**2 * dlt + q2 * L * dlt
# derived, CL convention, as an operator on h (no kernel needed):
W_der_CL = (-2 * l0 * d0(d0(htx)) - 2 * H * a(e) * d0(htx) + q2 * 2 * l0 * htx).subs(e, eta0)
# printed (72) local part divided by 3 for the W piece, after removing the V3+V4 pieces:
# printed (69)/3 = L[a^2Box + 2Ha d0 - 2H^2a^2 - Lap];  a^2 Box = -d0^2 - 2Ha d0 + Lap  (D = 4)
#   -> L[-d0^2 - 2 H^2 a^2]  in the kernel convention
K_W_pr_kernel = L * (-d0(d0(dlt)) - 2 * H**2 * a(e)**2 * dlt)
W_pr_CL = (2 * l0 * (-d0(d0(htx)) - 2 * H**2 * a(e)**2 * htx)).subs(e, eta0)

print('== (a) local part of W (per unit C_A k kappa^2 i), test function, Lap -> -q^2 ==')
print('   eps        exact            |exact-derived(kernel)|  |exact-derived(CL)|  |exact-printed(kernel)|  |exact-printed(CL)|')
for epsv in (sp.Rational(1, 100), sp.Rational(1, 1000), sp.Rational(1, 10000)):
    ex = act(K_W, epsv)
    dk = act(K_W_der_kernel, epsv)
    pk = act(K_W_pr_kernel, epsv)
    print(f'  {float(epsv):7.0e}  {mp.nstr(ex, 12):>16s}  {mp.nstr(abs(ex - dk), 5):>14s}  '
          f'{mp.nstr(abs(ex - sp.N(W_der_CL, 30)), 5):>18s}  {mp.nstr(abs(ex - pk), 5):>18s}  '
          f'{mp.nstr(abs(ex - sp.N(W_pr_CL, 30)), 5):>18s}')
print('   (V3, V4 local: -i L Lap delta each; acting gives 2 ln(a) q^2 h, identical in both conventions)')
ex3 = act(K_V3, sp.Rational(1, 10000))
print('   V3 local acting, eps=1e-4:', mp.nstr(ex3, 12), ' vs 2 ln(a) q^2 h:',
      mp.nstr(sp.N((2 * l0 * q2 * htx).subs(e, eta0), 30), 12))

print('== (b) (B.55):  -d0^2 = a^2 Box + (D-2) H a d0 - Lap  (symbolic D) ==')
D, Hs, t = sp.symbols('D H t')
f = sp.Function('f')(t)
lapf = sp.Symbol('lapf')                       # Lap f (spatial part, commutes)
aa = -1 / (Hs * t)
box = -aa**-2 * sp.diff(f, t, 2) - (D - 2) * Hs / aa * sp.diff(f, t) + aa**-2 * lapf
print('  ', sp.simplify(aa**2 * box + (D - 2) * Hs * aa * sp.diff(f, t) - lapf + sp.diff(f, t, 2)) == 0)
