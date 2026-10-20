"""check_frame_map.py -- T01 code check (6): effective equations in the two frames, C (57), A (1).

Purpose
    Check the frame map derived in T01 (derived items (c), (d)):
        physical field  phi = a^{1-D/2} phi~,
        delta S/delta phi(x) = a^{D/2-1} delta S~/delta phi~(x),
        M^2(x;x') = (a a')^{D/2-1} M~^2(x;x')   (both with the coordinate measure d^Dx'),
    so that the physical-frame equation
        d_mu(sqrt(-g^) g^^{mu nu} d_nu phi) - xi sqrt(-g^) R^ phi - int d^Dx' M^2 phi' = 0
    equals a^{D/2-1} times the rescaled-frame equation
        d^2 phi~ - int d^Dx' M~^2 phi~' = 0          (C (9) on g~ = eta).

Equations checked
    A (2) and its restatement, B (1) (curvature term), C (9), C (57); the
    consistency of the frame map with the free 2-point functions; A (1).

Method
    (a) Symbolic D: [d_mu(a^{D-2} eta^{mu nu} d_nu) - xi D(D-1) H^2 a^D](a^{1-D/2} f)
        = a^{D/2-1} d^2 f for arbitrary f(eta, x1), a = -1/(H eta),
        xi = (D-2)/(4(D-1)).
    (b) The printed curvature term of A (2)/B (1) (no sqrt(-g)) at D = 4:
        residual of the same identity.
    (c) Nonlocal term, numerically (mpmath, 30 digits): for a sample kernel
        M~^2(eta, eta'; r) and the mapped M^2 = (aa')^{D/2-1} M~^2, the
        integral int d^Dx' M^2 phi' equals a^{D/2-1} int d^Dx' M~^2 phi~' for
        D = 4 (and fails with the covariant measure sqrt(-g') d^Dx').
    (d) C (57): u~0 = e^{-ik eta}/sqrt(2k) solves the rescaled tree equation;
        u0 = a^{1-D/2} u~0 solves the physical tree equation at symbolic D;
        D = 4 gives u = u~/a; consistency with the phase of B (2).
    (e) Free 2-point functions: (aa')^{D/2-1} x [dS conformal propagator] =
        flat massless propagator (symbolic D), i.e. <phi~ phi~'> =
        (aa')^{D/2-1} <phi phi'>, the inverse of the kernel map.
        (Cross-check only; A (34), (63) and B (32) are targets of task T02.)
    (f) A (1): late-time |u|^2 = H^2/(2k^3) of the de Sitter massless mode with
        the canonical Wronskian, giving Delta^2_h = 16 G H^2/pi and
        Delta^2_R = G H^2/(pi eps) for |v|^2 = H^2/(2 k^3 eps).
    (g) Corollary for the mode equations in cosmic time (D = 4): the rescaled
        operator is -a^2 (d_t^2 + H d_t + k^2/a^2), the physical one
        -a^4 (d_t^2 + 3H d_t + 2H^2 + k^2/a^2); the second on u = u~/a is a times
        the first on u~.  (Pointer for task T29, owner of C (27).)

Expected result
    (a) residual 0; (b) residual 2 H^2 (a^3 - 1/a) f (nonzero);
    (c) agreement to 30 digits, covariant variant off; (d) all zero;
    (e) zero; (f) 16 G H^2/pi and G H^2/(pi eps); (g) zero residuals, True.

Runtime
    About 10 s.

Run
    python3 check_frame_map.py
"""
import time

import mpmath as mp
import sympy as sp

t0 = time.time()
D, H, et, x1, k, G, epsr = sp.symbols('D H eta x1 k G epsilon', positive=False)
Hp = sp.Symbol('H', positive=True)
kp = sp.Symbol('k', positive=True)
f = sp.Function('f')(et, x1)
a = -1 / (H * et)
xi = (D - 2) / (4 * (D - 1))
Rhat = D * (D - 1) * H ** 2

print('== (a) tree-level operator identity, symbolic D ==')
F = a ** (1 - D / 2) * f
lhs = -sp.diff(a ** (D - 2) * sp.diff(F, et), et) + a ** (D - 2) * sp.diff(F, x1, 2) - xi * Rhat * a ** D * F
rhs = a ** (D / 2 - 1) * (-sp.diff(f, et, 2) + sp.diff(f, x1, 2))
res = sp.simplify(sp.powsimp(sp.expand(sp.powsimp((lhs - rhs) / a ** (D / 2 - 1), force=True)), force=True))
print(f'  [d(a^(D-2) d) - xi R^ a^D](a^(1-D/2) f) - a^(D/2-1) d^2 f = {res}')
print('  -> delta S/delta phi = a^{D/2-1} delta S~/delta phi~ at tree level (background), for all D')

print('== (b) printed curvature term of A (2)/B (1) (no sqrt(-g)), D = 4 ==')
a4 = a
F4 = f / a4
lhs_pr = -sp.diff(a4 ** 2 * sp.diff(F4, et), et) + a4 ** 2 * sp.diff(F4, x1, 2) - sp.Rational(1, 6) * 12 * H ** 2 * F4
lhs_ok = -sp.diff(a4 ** 2 * sp.diff(F4, et), et) + a4 ** 2 * sp.diff(F4, x1, 2) - sp.Rational(1, 6) * 12 * H ** 2 * a4 ** 4 * F4
rhs4 = a4 * (-sp.diff(f, et, 2) + sp.diff(f, x1, 2))
print(f'  with sqrt(-g):    residual = {sp.simplify(lhs_ok - rhs4)}')
r_pr = sp.simplify(lhs_pr - rhs4)
print(f'  as printed:       residual = {sp.factor(r_pr)}  ;  equals 2H^2(a^3 - 1/a) f: '
      f'{sp.simplify(r_pr - 2 * H ** 2 * (a4 ** 3 - 1 / a4) * f) == 0}')

print('== (c) nonlocal term with the mapped kernel, D = 4, numerical (mpmath, 30 digits) ==')
mp.mp.dps = 30
Hn = mp.mpf('0.7')
an = lambda e: -1 / (Hn * e)
# sample rescaled-frame kernel (depends on eta, eta', r = |x - x'|) and sample field phi~(eta', r)
Mt = lambda e, ep, r: mp.e ** (-(e - ep) ** 2 - r ** 2) * (1 + e * ep)
pht = lambda ep, r: mp.cos(ep) * mp.e ** (-r ** 2 / 3) * (1 + r)
Dn = 4
p = mp.mpf(Dn) / 2 - 1
e0 = mp.mpf('-0.8')
def radial(fun):
    # int d^3x' -> 4 pi int r^2 dr ; eta' in (-3, -0.05)
    return mp.quad(lambda ep: 4 * mp.pi * mp.quad(lambda r: r ** 2 * fun(ep, r), [0, 6]), [-3, -0.05])
lhs_c = radial(lambda ep, r: (an(e0) * an(ep)) ** p * Mt(e0, ep, r) * an(ep) ** (-p) * pht(ep, r))   # int M^2 phi
rhs_c = an(e0) ** p * radial(lambda ep, r: Mt(e0, ep, r) * pht(ep, r))                              # a^p int M~^2 phi~
cov_c = radial(lambda ep, r: an(ep) ** Dn * (an(e0) * an(ep)) ** p * Mt(e0, ep, r) * an(ep) ** (-p) * pht(ep, r))
print(f'  int d^4x\' M^2 phi\'        = {mp.nstr(lhs_c, 25)}')
print(f'  a^(D/2-1) int M~^2 phi~\'  = {mp.nstr(rhs_c, 25)}')
print(f'  relative difference       = {mp.nstr(abs(lhs_c - rhs_c) / abs(rhs_c), 5)}')
print(f'  with sqrt(-g\') d^4x\' (wrong measure): {mp.nstr(an(e0) ** p * 0 + cov_c, 25)}  (differs)')

print('== (d) C (57): mode functions ==')
ut0 = sp.exp(-sp.I * kp * et) / sp.sqrt(2 * kp)
print(f'  rescaled tree equation (d_0^2 + k^2) u~0 = {sp.simplify(sp.diff(ut0, et, 2) + kp ** 2 * ut0)}')
u0 = a ** (1 - D / 2) * ut0
phys = -sp.diff(a ** (D - 2) * sp.diff(u0, et), et) - kp ** 2 * a ** (D - 2) * u0 - xi * Rhat * a ** D * u0
print(f'  physical tree equation on u0 = a^(1-D/2) u~0 (symbolic D): '
      f'{sp.simplify(sp.powsimp(sp.expand(sp.powsimp(phys / a ** (D / 2 - 1), force=True)), force=True))}')
print(f'  D = 4: u0 = a^(1-D/2) u~0 -> {sp.simplify((a ** (1 - D / 2)).subs(D, 4) * a)} * u~0 / a  (i.e. u = u~/a)')
eti = sp.Symbol('eta_i')
uB2 = sp.exp(-sp.I * kp * (et - eti)) / (sp.sqrt(2 * kp) * a)   # B (2): int_{t_i}^t dt'/a = eta - eta_i
print(f'  B (2) u0 divided by (u~0/a): {sp.simplify(uB2 / (ut0 / a))}  (a constant phase)')

print('== (e) free 2-point functions transform with (aa\')^{D/2-1} (inverse of the kernel map) ==')
ap, dx2 = sp.symbols('a_p Delta_x2', positive=True)
aa = sp.Symbol('a', positive=True)
y = aa * ap * Hp ** 2 * dx2
dS = Hp ** (D - 2) / (4 * sp.pi) ** (D / 2) * sp.gamma(D / 2 - 1) * (4 / y) ** (D / 2 - 1)
flat = sp.gamma(D / 2 - 1) / (4 * sp.pi) ** (D / 2) * (4 / dx2) ** (D / 2 - 1)
print(f'  (aa\')^(D/2-1) * dS conformal propagator - flat propagator = '
      f'{sp.simplify(sp.powsimp(sp.expand_power_base((aa * ap) ** (D / 2 - 1) * dS - flat, force=True), force=True))}')

print('== (f) A (1): tree-order power spectra (literature check) ==')
eta_s = sp.Symbol('eta', negative=True)
a_s = -1 / (Hp * eta_s)
u = Hp / sp.sqrt(2 * kp ** 3) * (1 + sp.I * kp * eta_s) * sp.exp(-sp.I * kp * eta_s)
# Wronskian in cosmic time: u du*/dt - u* du/dt = i/a^3, d/dt = (1/a) d/deta
wr = sp.simplify((u * sp.diff(sp.conjugate(u), eta_s) - sp.conjugate(u) * sp.diff(u, eta_s)) / a_s - sp.I / a_s ** 3)
late = sp.limit(sp.simplify(u * sp.conjugate(u)), eta_s, 0)
print(f'  canonical Wronskian residual: {wr};  late-time |u|^2 = {late}')
G = sp.Symbol('G', positive=True); epsl = sp.Symbol('epsilon', positive=True)
print(f'  Delta^2_h = k^3/(2 pi^2) * 64 pi G * |u|^2 -> {sp.simplify(kp ** 3 / (2 * sp.pi ** 2) * 64 * sp.pi * G * late)}')
print(f'  Delta^2_R = k^3/(2 pi^2) * 4 pi G * |v|^2, |v|^2 = |u|^2/eps -> '
      f'{sp.simplify(kp ** 3 / (2 * sp.pi ** 2) * 4 * sp.pi * G * late / epsl)}')
print('== (g) corollary: plane-wave mode operators in cosmic time t (a = e^{Ht}, d/deta = a d/dt), D = 4 ==')
tt = sp.Symbol('t', real=True)
at = sp.exp(Hp * tt)
U = sp.Function('U')(tt)
deta = lambda F: at * sp.diff(F, tt)
resc = -deta(deta(U)) - kp ** 2 * U                         # (d^2 phi~)/e^{ikx} = (-d_eta^2 - k^2) u~
resc_t = -at ** 2 * (sp.diff(U, tt, 2) + Hp * sp.diff(U, tt) + kp ** 2 * U / at ** 2)
print(f'  rescaled: (-d_eta^2 - k^2) u~ + a^2 (u~_tt + H u~_t + k^2 u~/a^2) = {sp.simplify(resc - resc_t)}')
u_ = sp.Function('u')(tt)
phys = -deta(at ** 2 * deta(u_)) - kp ** 2 * at ** 2 * u_ - 2 * Hp ** 2 * at ** 4 * u_
phys_t = -at ** 4 * (sp.diff(u_, tt, 2) + 3 * Hp * sp.diff(u_, tt) + 2 * Hp ** 2 * u_ + kp ** 2 * u_ / at ** 2)
print(f'  physical: [d(a^2 d) - 2H^2 a^4](u e^{{ikx}})/e^{{ikx}} + a^4 (u_tt + 3H u_t + 2H^2 u + k^2 u/a^2) = '
      f'{sp.simplify(phys - phys_t)}')
mapped = phys.subs(u_, U / at).doit()
print(f'  physical operator on u = u~/a equals a x rescaled operator on u~: {sp.simplify(mapped - at * resc) == 0}')
print('  -> rescaled-frame one-loop mode equation: u~_tt + H u~_t + k^2 u~/a^2 = -(1/a^2) int d^4x\' M~^2 u~0\' e^{ik.(x\'-x)}')
print('     physical-frame:                       u_tt + 3H u_t + 2H^2 u + k^2 u/a^2 = -(1/a^4) int d^4x\' M^2 u0\' e^{ik.(x\'-x)}')
print('     (C (27), owned by task T29, prints 3H with u~ and 1/a^2; noted here, no T01 verdict)')
print(f'total runtime {time.time() - t0:.1f} s')
