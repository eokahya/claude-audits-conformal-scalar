"""check_ode_numeric.py -- numerical integration of the late-time mode equation for the six sources of
Paper C (28)-(33), with both operators (derived c = 1 and printed c = 3) and with the k^2/a^2 term kept.

Equation (units H = 1, s = ln a = H t, initial time eta_i = -1/H <-> s = 0):
    u'' + c u' + k^2 e^{-2s} u = S(e^s),     u(0) = u'(0) = 0.
For each candidate particular solution P (derived, printed), Delta(s) = u(s) - P(s) must tend to a constant
(the "Constant" of (28)-(33)) if P is right; a wrong subleading term shows up as a growing Delta.

Two independent integrators:
  (i)  classical RK4 in double precision (step h = 5e-4) on [0, 20];
  (ii) Green's-function quadrature in mpmath (30 digits) at s = 12, 16, 20:
       c = 1:  u(s) = int_0^s [sin(k(eta - eta'))/k] e^{s'} S(s') ds',  eta = -e^{-s}   (from u~'' + k^2 u~ = a^2 S);
       c = 3:  in conformal time the operator is a^-2 [d_eta^2 - (2/eta) d_eta + k^2], homogeneous solutions
               y1 = (1 + ik eta) e^{-ik eta}, y2 = conj(y1), Wronskian 2 i k^3 eta^2;
               u(s) = int_0^s [y2(eta) y1(eta') - y1(eta) y2(eta')]/W(eta') e^{s'} S(s') ds'  (k = 0: (1-e^{-3(s-s')})/3).
The settling test uses (ii) (30 digits; the solutions reach 1e9, beyond the absolute accuracy of (i)).

Expected result: Delta_derived(s) settles to a constant (|Delta(20) - Delta(16)| < 1e-5, from decaying terms),
for both k = 0 and k = 0.5; Delta_printed grows for every source with c = 1 and for (31) with c = 3 (like
+a/16).  RK4 and quadrature agree to ~1e-12 relative.   Runtime: ~1 min.
"""
import math
import cmath
import mpmath as mp

mp.mp.dps = 30

SRC = {
    '(28) a': lambda s: math.exp(s),
    '(29) 1': lambda s: 1.0,
    '(30) 1/a': lambda s: math.exp(-s),
    '(31) a ln a': lambda s: s*math.exp(s),
    '(32) ln a': lambda s: s,
    '(33) ln(a)/a': lambda s: s*math.exp(-s),
}

DERIVED = {
    1: {'(28) a': lambda s: math.exp(s)/2,
        '(29) 1': lambda s: s,
        '(30) 1/a': lambda s: -s*math.exp(-s),
        '(31) a ln a': lambda s: (s/2 - 0.75)*math.exp(s),
        '(32) ln a': lambda s: s*s/2 - s,
        '(33) ln(a)/a': lambda s: -(s*s/2 + s)*math.exp(-s)},
    3: {'(28) a': lambda s: math.exp(s)/4,
        '(29) 1': lambda s: s/3,
        '(30) 1/a': lambda s: -math.exp(-s)/2,
        '(31) a ln a': lambda s: (s/4 - 5/16)*math.exp(s),
        '(32) ln a': lambda s: s*s/6 - s/9,
        '(33) ln(a)/a': lambda s: -(s/2 + 0.25)*math.exp(-s)},
}

PRINTED = {
    '(28) a': lambda s: math.exp(s)/4,
    '(29) 1': lambda s: s/3,
    '(30) 1/a': lambda s: -math.exp(-s)/2,
    '(31) a ln a': lambda s: (s/4 - 0.25)*math.exp(s),
    '(32) ln a': lambda s: s*s/6 - s/9,
    '(33) ln(a)/a': lambda s: -(s/2 + 0.25)*math.exp(-s),
}


def rk4(c, kk, S, s_out, h=5e-4):
    """integrate u'' = S(s) - c u' - kk^2 e^{-2s} u from s = 0 with zero data; return u at the s_out points."""
    def f(s, y):
        u, v = y
        return (v, S(s) - c*v - kk*kk*math.exp(-2*s)*u)
    s, y = 0.0, (0.0 + 0j, 0.0 + 0j)
    out = {}
    targets = sorted(s_out)
    for st in targets:
        n = int(round((st - s)/h))
        for _ in range(n):
            k1 = f(s, y)
            k2 = f(s + h/2, (y[0] + h/2*k1[0], y[1] + h/2*k1[1]))
            k3 = f(s + h/2, (y[0] + h/2*k2[0], y[1] + h/2*k2[1]))
            k4 = f(s + h, (y[0] + h*k3[0], y[1] + h*k3[1]))
            y = (y[0] + h/6*(k1[0] + 2*k2[0] + 2*k3[0] + k4[0]), y[1] + h/6*(k1[1] + 2*k2[1] + 2*k3[1] + k4[1]))
            s += h
        out[st] = y[0]
    return out


SRC_MP = {
    '(28) a': lambda s: mp.exp(s),
    '(29) 1': lambda s: mp.mpf(1),
    '(30) 1/a': lambda s: mp.exp(-s),
    '(31) a ln a': lambda s: s*mp.exp(s),
    '(32) ln a': lambda s: s,
    '(33) ln(a)/a': lambda s: s*mp.exp(-s),
}


def green(c, kk, S, s):
    s = mp.mpf(s)
    kk = mp.mpf(kk)
    pts = mp.linspace(0, s, int(s) + 2)
    eta = -mp.exp(-s)
    if c == 1:
        if kk == 0:
            ker = lambda sp_: (eta + mp.exp(-sp_))
        else:
            ker = lambda sp_: mp.sin(kk*(eta + mp.exp(-sp_)))/kk
        return mp.quad(lambda sp_: ker(sp_)*mp.exp(sp_)*S(sp_), pts)
    if c == 3:
        if kk == 0:
            return mp.quad(lambda sp_: (1 - mp.exp(-3*(s - sp_)))/3*S(sp_), pts)
        y1 = lambda e: (1 + 1j*kk*e)*mp.exp(-1j*kk*e)
        y2 = lambda e: (1 - 1j*kk*e)*mp.exp(1j*kk*e)
        W = lambda e: 2j*kk**3*e**2
        def integrand(sp_):
            ep = -mp.exp(-sp_)
            return (y2(eta)*y1(ep) - y1(eta)*y2(ep))/W(ep)*mp.exp(sp_)*S(sp_)
        return mp.quad(integrand, pts)
    raise ValueError


if __name__ == '__main__':
    import time
    t0 = time.time()
    s_list = [12.0, 16.0, 20.0]
    summary = []
    for c in (1, 3):
        for kk in (0.0, 0.5):
            print('operator d_t^2 + %d H d_t + k^2/a^2,  k/H = %.1f' % (c, kk))
            print('   %-14s %-44s %-44s' % ('source', 'Delta_derived at s=12,16,20', 'Delta_printed at s=12,16,20'))
            for name, S in SRC.items():
                u = {s: complex(green(c, kk, SRC_MP[name], s)) for s in s_list}
                dd = [u[s] - DERIVED[c][name](s) for s in s_list]
                dp = [u[s] - PRINTED[name](s) for s in s_list]
                settle_d = abs(dd[2] - dd[1])
                settle_p = abs(dp[2] - dp[1])
                summary.append((c, kk, name, settle_d, settle_p))
                fmt = lambda z: '%.6g' % z.real if abs(z.imag) < 1e-12 else '%.4g%+.4gi' % (z.real, z.imag)
                print('   %-14s %-44s %-44s' % (name, ', '.join(fmt(z) for z in dd), ', '.join(fmt(z) for z in dp)))
    print()
    print('settling test |Delta(20) - Delta(16)|:')
    ok = True
    for c, kk, name, sd, spr in summary:
        good = sd < 1e-5
        ok &= good
        print('   c=%d k=%.1f %-14s derived: %.2e   printed: %.2e   %s' % (c, kk, name, sd, spr,
              'derived settles' if good else 'DERIVED DOES NOT SETTLE'))
    print('derived particular solutions confirmed numerically:', ok)
    print()
    print('cross-check RK4 versus Green-function quadrature at s = 20:')
    for c, kk in ((1, 0.0), (1, 0.5), (3, 0.0), (3, 0.5)):
        for name in SRC:
            u_rk = rk4(c, kk, SRC[name], [20.0])[20.0]
            u_gr = green(c, mp.mpf(kk), SRC_MP[name], 20)
            rel = abs(complex(u_gr) - u_rk)/abs(complex(u_gr))
            print('   c=%d k=%.1f %-14s RK4 %-28s quad %-28s rel.diff %.1e' % (c, kk, name, '%.12g%+.3gi' % (u_rk.real, u_rk.imag),
                  mp.nstr(u_gr, 12), rel))
    print('runtime %.1f s' % (time.time() - t0))
