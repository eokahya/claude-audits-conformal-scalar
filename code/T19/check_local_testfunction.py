"""check_local_testfunction.py -- test-function check of the LOCAL part of the T19 logarithm terms.

Purpose
    The ln(aa') parts of terms 2, 5, 6 of Paper B (B.104) are (per unit kappa~^2 k H^2)
        K_log = C4 [a'^2 d_0^2 + a^2 d'_0^2] G - C1 (a^2 + a'^2) Lap G ,    G = i Delta_cf.
    Paper B states that (B.112) contains "only nonlocal pieces" and gives no local term.
    The derivation (notes, T19) gives, exactly,
        K_log = (C4 - C1)(a^2 + a'^2) Lap G  -  i C4 (a^2 + a'^2) delta^D(x - x'),
    i.e. a local part -2 i C4 a^2 delta^D survives.  This script tests that claim by letting
    the kernel act on a test function.

Method
    (a) Spatial Fourier mode: with a test function h(eta') exp(i q.x'), the spatial integral
        replaces G by its Fourier transform K(eta, eta') = exp(-i q |eta - eta'|)/(2q) (see (c))
        and Lap by -q^2.  The kink |eta - eta'| is regularized in two different ways,
          s1 = sqrt((eta-eta')^2 + eps^2)     and     s2 = (eta-eta') tanh((eta-eta')/eps),
        the regularized kernel acts on a smooth compactly supported bump h by mpmath quadrature
        (30 digits), and we form
          Delta(eps) = int d eta' K_log,eps(eta0, eta') h(eta')
                       - int d eta' (C4 - C1)(a^2 + a'^2)(-q^2) K(eta0, eta') h(eta').
        Derived: Delta -> -2 i C4 a(eta0)^2 h(eta0).  Printed (no local part): Delta -> 0.
        eps = 1e-2, 1e-3, 1e-4; D = 4 values C1 = 4, C4 = 12.  (The mode function is the same in
        every D, so only C4 carries the D dependence: local part -8 i (D-1)/(D-3) a^2 delta^D.)
    (b) The same with the nonlocal part split off term by term: term 5 alone must give
        -i C4 a'^2 delta -> -i C4 a(eta0)^2 h(eta0); term 2 alone has no local part.
    (c) Numerical check of the input used in (a): at D = 4,
          int d^3r exp(-i q.r) / (4 pi^2 [r^2 - (t - i e)^2]) = exp(-i q (t - i e)) / (2q),
        i.e. the 3D Fourier transform of i Delta_cf of (B.58), for finite e (exact for any e > 0).

Expected result
    (a), (b): |Delta - derived| decreases with eps (to ~1e-4 or better at eps = 1e-4) for both
    regularizations; |Delta - 0| stays O(1) (equal to 2 C4 a^2 |h|).  (c) agreement ~1e-15 or better.

Runtime  ~20 s.
"""
import sympy as sp
import mpmath as mp

mp.mp.dps = 30
Hs, q2 = sp.Rational(4, 5), sp.Rational(169, 100)       # H, q^2 (q = 13/10)
q = sp.sqrt(q2)
eta0 = sp.Rational(-11, 10)
C1, C4 = 4, 12
e, ep, eps = sp.symbols('eta etap epsilon', real=True)
a = lambda t: -1 / (Hs * t)
lo, hi = sp.Rational(-3, 2), sp.Rational(-1, 2)
c0, w0 = (lo + hi) / 2, (hi - lo) / 2
z = (ep - c0) / w0
h_expr = sp.exp(-1 / (1 - z**2)) * (1 + ep / 3)              # bump supported on (-3/2, -1/2)


def h_num(t):
    t = mp.mpf(t)
    zz = (t - mp.mpf(c0)) / mp.mpf(w0)
    return mp.e**(-1 / (1 - zz**2)) * (1 + t / 3) if abs(zz) < 1 else mp.mpf(0)


def kernels(sreg):
    K = sp.exp(-sp.I * q * sreg) / (2 * q)
    d0 = lambda f: sp.diff(f, e)
    d0p = lambda f: sp.diff(f, ep)
    k5 = C4 * a(ep)**2 * d0(d0(K))
    k6 = C4 * a(e)**2 * d0p(d0p(K))
    k2 = -C1 * (a(e)**2 + a(ep)**2) * (-q2) * K
    return k2, k5, k6


def act(kexpr, epsv, extra_pts=True):
    f = sp.lambdify(ep, kexpr.subs({eps: epsv, e: eta0}), 'mpmath')
    g = lambda t: f(t) * h_num(t)
    pts = [lo]
    if extra_pts:
        for m in (-40, -10, -3, -1, 0, 1, 3, 10, 40):
            pts.append(eta0 + m * epsv)
    else:
        pts.append(eta0)
    pts.append(hi)
    pts = sorted(set(sp.N(p_, 30) for p_ in pts))
    return mp.quad(g, [mp.mpf(str(p_)) for p_ in pts])


def main():
    Kexact = sp.exp(-sp.I * q * sp.Abs(e - ep)) / (2 * q)
    nl_tot = (C4 - C1) * (a(e)**2 + a(ep)**2) * (-q2) * Kexact
    nl_5 = C4 * a(ep)**2 * (-q2) * Kexact
    N_tot = act(nl_tot, sp.Rational(1, 10), extra_pts=False)
    N_5 = act(nl_5, sp.Rational(1, 10), extra_pts=False)
    hv = h_num(eta0)
    a0 = mp.mpf(sp.N(a(eta0), 30))
    der_tot = -2j * C4 * a0**2 * hv
    der_5 = -1j * C4 * a0**2 * hv
    print(f'   eta0 = {eta0}, h(eta0) = {mp.nstr(hv, 12)}, derived local action -2 i C4 a^2 h = {mp.nstr(der_tot, 12)}')
    for name, sreg in (('s1 = sqrt(d^2+eps^2)', sp.sqrt((e - ep)**2 + eps**2)),
                       ('s2 = d tanh(d/eps)', (e - ep) * sp.tanh((e - ep) / eps))):
        k2, k5, k6 = kernels(sreg)
        print(f'== (a) total log kernel, regularization {name} ==')
        print('     eps      Delta(eps)                              |Delta - derived|   |Delta - printed(0)|')
        for epsv in (sp.Rational(1, 100), sp.Rational(1, 1000), sp.Rational(1, 10000)):
            J = act(k2 + k5 + k6, epsv)
            Dl = J - N_tot
            print(f'   {float(epsv):7.0e}  {mp.nstr(Dl, 14):>38s}  {mp.nstr(abs(Dl - der_tot), 4):>12s}  {mp.nstr(abs(Dl), 6):>12s}')
        print(f'== (b) term by term, regularization {name}, eps = 1e-4 ==')
        epsv = sp.Rational(1, 10000)
        J5 = act(k5, epsv)
        print(f'   term 5: Delta = {mp.nstr(J5 - N_5, 14)}   derived -i C4 a^2 h = {mp.nstr(der_5, 14)}'
              f'   |diff| = {mp.nstr(abs(J5 - N_5 - der_5), 4)}')
        J2 = act(k2, epsv)
        N2 = act(-C1 * (a(e)**2 + a(ep)**2) * (-q2) * Kexact, sp.Rational(1, 10), extra_pts=False)
        print(f'   term 2: Delta = {mp.nstr(J2 - N2, 6)}  (no local part expected)')

    print('== (c) 3D Fourier transform of 1/(4 pi^2 [r^2 - (t - i e)^2]) vs exp(-i q (t - i e))/(2q) ==')
    for (tv, ev, qv) in ((mp.mpf('0.7'), mp.mpf('0.3'), mp.mpf('1.3')), (mp.mpf('1.5'), mp.mpf('0.2'), mp.mpf('2.1'))):
        tau = tv - 1j * ev
        f = lambda r: r * mp.sin(qv * r) / (r**2 - tau**2) / (mp.pi * qv)
        val = mp.quad(f, [0, tv, 2 * tv]) + mp.quadosc(f, [2 * tv, mp.inf], omega=qv)
        ref = mp.e**(-1j * qv * tau) / (2 * qv)
        print(f'   t={tv}, e={ev}, q={qv}: numeric {mp.nstr(val, 15)}  formula {mp.nstr(ref, 15)}  |diff| {mp.nstr(abs(val - ref), 3)}')


if __name__ == '__main__':
    main()
