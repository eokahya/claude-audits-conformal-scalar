"""check_massive_exact.py -- exact-solution test of the physical-time operator of Paper C (27) and of the sign of
the local correction, using the Delta c3 term of C (43) alone.

Idea
    The local term  -iM^2 = i kappa^2 a^2 Delta c3 H^4 delta^4  of C (43) gives M^2 = -kappa^2 a^2 Delta c3 H^4 delta^4,
    so C (20) becomes  d^2 phi~ + mu a^2 H^2 phi~ = 0,  mu = kappa^2 Delta c3 H^2  (a constant mass term
    m^2 = -mu H^2 of the ORIGINAL field: a^2 m^2 phi~ in the rescaled frame).  This is exactly solvable, so the
    coefficient of ln a in u~/u~0 can be read off without perturbation theory:
      (1) original frame, standard massive CC scalar:  u'' + 3H u' + (2H^2 + m^2) u = 0 (t-derivatives); u ~ a^{-p}
          with p^2 - 3p + 2 + m^2/H^2 = 0; growing branch p = [3 - sqrt(1 - 4 m^2/H^2)]/2, and u~ = a u ~ a^{1-p}.
      (2) rescaled frame:  u~'' + (k^2 - mu/eta^2) u~ = 0  ->  u~ = sqrt(-eta) H^(1)_nu(-k eta), nu^2 = 1/4 + mu;
          late time u~ ~ (-eta)^{1/2 - nu} = (H a)^{nu - 1/2}.
      (3) first order in mu:  d/dmu of the exponent at mu = 0 must equal the perturbative coefficient of ln a in
          u~1/u~0(0) per unit mu:  1 for the derived operator d_t^2 + H d_t, 1/3 for the printed d_t^2 + 3H d_t.
    Numerically: the Hankel solution is checked against the ODE, and the late-time slope
    d ln|u~|/d ln a is evaluated with mpmath for mu = 1e-3.

Expected result: exponent 1 - p = nu - 1/2 = mu - mu^2 + ...; slope -> mu (derived operator), not mu/3.
Runtime: ~5 s.
"""
import sympy as sp
import mpmath as mp

mp.mp.dps = 30


def symbolic():
    mu = sp.Symbol('mu', positive=True)
    Hs = sp.Symbol('H', positive=True)
    m2 = -mu*Hs**2
    p = (3 - sp.sqrt(1 - 4*m2/Hs**2))/2
    expo_orig = sp.series(1 - p, mu, 0, 3).removeO()            # exponent of a in u~ = a u
    nu = sp.sqrt(sp.Rational(1, 4) + mu)
    expo_resc = sp.series(nu - sp.Rational(1, 2), mu, 0, 3).removeO()
    # perturbative: operator theta^2 + c theta on u~0(0)(1 + mu X ln a): (theta^2 + c theta)(mu X L) = mu  ->  X = 1/c
    X = {c: sp.Rational(1, c) for c in (1, 3)}
    print('original-frame exponent of a in u~ = a u : ', expo_orig)
    print('rescaled-frame Hankel exponent nu - 1/2   : ', expo_resc)
    print('perturbative ln a coefficient per mu: derived operator (c=1):', X[1], '; printed operator (c=3):', X[3])
    ok = sp.simplify(expo_orig - expo_resc) == 0 and sp.diff(expo_orig, mu).subs(mu, 0) == X[1]
    print('exact first-order coefficient = derived operator value 1:', ok)
    return ok


def numeric(muv=mp.mpf('1e-3'), kk=mp.mpf('0.5')):
    nu = mp.sqrt(mp.mpf(1)/4 + muv)
    u = lambda e: mp.sqrt(-e)*mp.hankel1(nu, -kk*e)
    # ODE residual u'' + (k^2 - mu/eta^2) u at a sample point
    e0 = mp.mpf('-0.37')
    res = mp.diff(u, e0, 2) + (kk**2 - muv/e0**2)*u(e0)
    print('Hankel solution: ODE residual at eta = -0.37: %s (|u| = %s)' % (mp.nstr(abs(res), 3), mp.nstr(abs(u(e0)), 6)))
    # late-time slope d ln|u~| / d ln a at a = e^30 (H = 1)
    lnu = lambda s: mp.log(abs(u(-mp.exp(-s))))
    slope = mp.diff(lnu, mp.mpf(30))
    print('late-time slope d ln|u~|/d ln a at a = e^30, mu = %s: %s ; nu - 1/2 = %s ; mu/3 = %s'
          % (mp.nstr(muv, 3), mp.nstr(slope, 12), mp.nstr(nu - mp.mpf(1)/2, 12), mp.nstr(muv/3, 6)))
    ok = abs(res) < mp.mpf('1e-20') and abs(slope - (nu - mp.mpf(1)/2)) < mp.mpf('1e-9')
    print('slope = nu - 1/2 = mu + O(mu^2) (not mu/3):', ok)
    return ok


if __name__ == '__main__':
    import time
    t0 = time.time()
    r1 = symbolic()
    r2 = numeric()
    print('ALL OK' if (r1 and r2) else 'SOME CHECK FAILED', ' runtime %.1f s' % (time.time() - t0))
