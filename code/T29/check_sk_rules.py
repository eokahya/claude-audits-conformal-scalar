"""check_sk_rules.py -- independent checks of the Schwinger-Keldysh set-up, Paper C (14)-(20), A (131)-(132),
B (178).

Equations checked
  (15)-(18)  the four polarities via y -> y_{pm pm}: built from the Wightman function of the rescaled CC field.
             Check 1: the mode sum  W = int d^{D-1}k/(2pi)^{D-1} e^{ik.r} e^{-ik tau}/(2k)  equals the closed
             form  Gamma(D/2-1)/(4 pi^{D/2}) [r^2 - tau^2]^{1-D/2}  (= (aa')^{D/2-1} F(y_W) of B (32)) with
             tau = Delta eta - i delta, for D = 4, 5, 6 (mpmath quadrature at sample points).  This fixes which
             i delta goes with which ordering: W(x;x') -> (Delta eta - i delta)^2 [= y_{-+}],
             W(x';x) -> (Delta eta + i delta)^2 [= y_{+-}].
  (20)       causality and reality of M^2_ret = M^2_{++} + M^2_{+-} with the KW08 rule
             -iM^2_{+-} = -[nonlocal -iM^2_{++}]_{y -> y_{+-}}:
             Check 2: for f = 1/x, ln(x)/x, ln x, ln^2 x (x = y/4), f(y_{++}/4) - f(y_{+-}/4) vanishes for
             eta' > eta and at spacelike separation, and is purely imaginary inside the past light cone, so
             i [f(y_{++}/4) - f(y_{+-}/4)] is real.  Without the sign reversal (the literal text of C below (20)),
             the combination f(y_{++}) + f(y_{+-}) is neither zero for eta' > eta nor real.
  (19)->(20) Check 3: variation of the SK effective action with respect to phi_+ at phi_+ = phi_- = Phi, on a
             discretised (finite-dimensional) version with symbolic matrices: gives K Phi - (M_{++} + M_{+-}) Phi,
             using M_{-+} = M_{+-}^T and M_{++} = M_{++}^T.

Method: mpmath quadrature (30 digits) and SymPy matrix algebra.
Expected result: all checks print OK.   Runtime: ~20 s.
"""
import mpmath as mp
import sympy as sp

mp.mp.dps = 30


# ---------------------------------------------------------------------------------------------
# Check 1: Wightman function from the mode sum, general D
# ---------------------------------------------------------------------------------------------
def wightman_mode_sum(D, r, tau):
    """int d^{n}k/(2pi)^n e^{ik.r} e^{-ik tau}/(2k), n = D-1, Im tau < 0.
    Angular integral: int d^n k e^{ik.r} f(k) = (2pi)^{n/2} r^{1-n/2} int_0^oo k^{n/2} J_{n/2-1}(kr) f(k) dk."""
    n = D - 1
    pref = (2*mp.pi)**(mp.mpf(n)/2)*r**(1 - mp.mpf(n)/2)/(2*mp.pi)**n
    f = lambda kk: kk**(mp.mpf(n)/2)*mp.besselj(mp.mpf(n)/2 - 1, kk*r)*mp.exp(-1j*kk*tau)/(2*kk)
    return pref*mp.quad(f, [0, 1, 2, 5, 10, 20, 40, mp.inf])


def wightman_closed(D, r, tau):
    return mp.gamma(mp.mpf(D)/2 - 1)/(4*mp.pi**(mp.mpf(D)/2))*(r**2 - tau**2)**(1 - mp.mpf(D)/2)


def check1():
    print('Check 1: Wightman function, mode sum versus Gamma(D/2-1)/(4 pi^{D/2}) [r^2-(Delta eta - i delta)^2]^{1-D/2}')
    ok = True
    for D in (4, 5, 6):
        for (r, de, dl) in [(0.7, 0.3, 0.4), (0.7, 1.1, 0.4), (0.5, -0.9, 0.3), (1.2, 0.0, 0.5)]:
            r, de, dl = mp.mpf(r), mp.mpf(de), mp.mpf(dl)
            tau = de - 1j*dl
            ms = wightman_mode_sum(D, r, tau)
            cf = wightman_closed(D, r, tau)
            rel = abs(ms - cf)/abs(cf)
            ok &= rel < mp.mpf('1e-15')
            print('   D=%d r=%s Deta=%5s delta=%s : mode sum %s, closed %s, rel.diff %s'
                  % (D, mp.nstr(r, 3), mp.nstr(de, 3), mp.nstr(dl, 3), mp.nstr(ms, 12), mp.nstr(cf, 12),
                     mp.nstr(rel, 3)))
    # W(x';x) has tau' = -(Delta eta) - i delta, i.e. (Delta eta + i delta)^2 = the y_{+-} of C (16)
    r, de, dl = mp.mpf('0.7'), mp.mpf('1.1'), mp.mpf('0.4')
    w_swapped = wightman_closed(4, r, -de - 1j*dl)
    y_pm_form = 1/(4*mp.pi**2*(r**2 - (de + 1j*dl)**2))
    ok &= abs(w_swapped - y_pm_form) < mp.mpf('1e-25')
    print('   W(x\';x) = 1/(4 pi^2 [r^2 - (Delta eta + i delta)^2]) (the y_{+-} of (16)):', abs(w_swapped - y_pm_form) < 1e-25)
    print('   Check 1', 'OK' if ok else 'FAILED')
    return ok


# ---------------------------------------------------------------------------------------------
# Check 2: causality and reality of the retarded combination
# ---------------------------------------------------------------------------------------------
def y_pol(pol, r, de, dl, a=mp.mpf(2), ap=mp.mpf(3), H=mp.mpf(1)):
    if pol == '++':
        return a*ap*H**2*(r**2 - (abs(de) - 1j*dl)**2)
    if pol == '+-':
        return a*ap*H**2*(r**2 - (de + 1j*dl)**2)
    raise ValueError


FUNCS = {
    '1/x': lambda x: 1/x,
    'ln(x)/x': lambda x: mp.log(x)/x,
    'ln x': lambda x: mp.log(x),
    'ln^2 x': lambda x: mp.log(x)**2,
}


def check2():
    print('Check 2: f(y++/4) - f(y+-/4)  [KW08 rule: M^2_ret,nonlocal = i x coefficient x (difference)]')
    ok = True
    dl = mp.mpf('1e-20')
    cases = [('eta\' > eta (future)', mp.mpf('0.3'), mp.mpf('-0.8')),
             ('spacelike', mp.mpf('0.9'), mp.mpf('0.4')),
             ('inside past light cone', mp.mpf('0.3'), mp.mpf('0.8'))]
    for name, f in FUNCS.items():
        for lab, r, de in cases:
            d = f(y_pol('++', r, de, dl)/4) - f(y_pol('+-', r, de, dl)/4)
            s = f(y_pol('++', r, de, dl)/4) + f(y_pol('+-', r, de, dl)/4)
            if lab.startswith('inside'):
                good = abs(mp.re(d)) < mp.mpf('1e-15')          # purely imaginary (1/x: zero off the cone)
            else:
                good = abs(d) < mp.mpf('1e-15')
            ok &= good
            print('   %-8s %-24s diff = %-38s  (sum, no sign reversal: %s)'
                  % (name, lab, mp.nstr(d, 10), mp.nstr(s, 8)))
    # 1/x: the difference is supported on the light cone, Delta(1/x) = -8 pi i delta(y_r) (prior Ch. 9, E6),
    # y_r = a a' H^2 (r^2 - Deta^2).  Integrate over r with a test function at finite delta:
    a, ap, H = mp.mpf(2), mp.mpf(3), mp.mpf(1)
    de, dlf = mp.mpf('0.8'), mp.mpf('1e-4')
    g = lambda r: mp.exp(-r)*r**2
    integrand = lambda r: g(r)*(4/y_pol('++', r, de, dlf) - 4/y_pol('+-', r, de, dlf))
    num = mp.quad(integrand, [0, de - 10*dlf, de, de + 10*dlf, 3, mp.inf])
    pred = -8j*mp.pi*g(de)/(a*ap*H**2*2*de)          # int dr g(r) delta(a a' H^2 (r^2 - de^2))
    good = abs(num - pred) < mp.mpf('1e-3')*abs(pred)
    ok &= good
    print('   1/x across the light cone (delta=1e-4): int dr g(r) Delta(1/x) = %s, -8 pi i int g delta(y_r) = %s'
          % (mp.nstr(num, 10), mp.nstr(pred, 10)))
    print('   => i*(difference) is real; zero for eta\' > eta and at spacelike separation.  Check 2',
          'OK' if ok else 'FAILED')
    return ok


# ---------------------------------------------------------------------------------------------
# Check 3: variation of the SK effective action (19) -> (20), discretised
# ---------------------------------------------------------------------------------------------
def check3(n=3):
    print('Check 3: d Gamma / d phi_+ at phi_+ = phi_- = Phi  (discretised, n = %d sites)' % n)
    K = sp.Matrix(n, n, lambda i, j: sp.Symbol('K_%d%d' % (min(i, j), max(i, j))))          # symmetric kinetic
    Mpp = sp.Matrix(n, n, lambda i, j: sp.Symbol('Mpp_%d%d' % (min(i, j), max(i, j))))      # symmetric
    Mmm = sp.Matrix(n, n, lambda i, j: sp.Symbol('Mmm_%d%d' % (min(i, j), max(i, j))))      # symmetric
    Mpm = sp.Matrix(n, n, lambda i, j: sp.Symbol('Mpm_%d%d' % (i, j)))                       # general
    Mmp = Mpm.T                                                                               # M_{-+}(x';x)=M_{+-}(x;x')
    pp = sp.Matrix(sp.symbols('pp0:%d' % n))
    pm = sp.Matrix(sp.symbols('pm0:%d' % n))
    Phi = sp.Matrix(sp.symbols('Phi0:%d' % n))
    S = lambda f: (f.T*K*f)[0]/2
    Gam = S(pp) - S(pm) - sp.Rational(1, 2)*((pp.T*Mpp*pp)[0] + (pp.T*Mpm*pm)[0] + (pm.T*Mmp*pp)[0] + (pm.T*Mmm*pm)[0])
    grad = sp.Matrix([sp.diff(Gam, v) for v in pp])
    sub = {**{pp[i]: Phi[i] for i in range(n)}, **{pm[i]: Phi[i] for i in range(n)}}
    lhs = grad.subs(sub)
    rhs = K*Phi - (Mpp + Mpm)*Phi
    ok = sp.simplify(lhs - rhs) == sp.zeros(n, 1)
    # variation with respect to phi_-: -[K Phi + (M_{-+} + M_{--}) Phi] -- the same equation when
    # M_{--} = -conj(M_{++}), M_{-+} = -conj(M_{+-}) and M_{++}+M_{+-} is real (shown in check 2)
    gradm = sp.Matrix([sp.diff(Gam, v) for v in pm]).subs(sub)
    ok2 = sp.simplify(gradm - (-(K*Phi) - (Mmp.T.T + Mmm)*Phi)) == sp.zeros(n, 1)
    print('   grad_+ = K Phi - (M++ + M+-) Phi :', ok, ';  grad_- = -K Phi - (M-+ + M--) Phi :', ok2)
    print('   Check 3', 'OK' if (ok and ok2) else 'FAILED')
    return ok and ok2


if __name__ == '__main__':
    import time
    t0 = time.time()
    r1 = check1()
    r2 = check2()
    r3 = check3()
    print('ALL OK' if (r1 and r2 and r3) else 'SOME CHECK FAILED', ' runtime %.1f s' % (time.time() - t0))
