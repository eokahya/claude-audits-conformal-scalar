"""check_local_source.py -- the local one-loop correction, Paper C (44), from all delta^4 terms of C (43).

Part A (distributional meaning of the delta^4 terms; independent of derived.local_operator_on)
    delta(eta - eta') is replaced by a normalised Gaussian g_sigma(eta - eta').  For every structure O of (43)
    (with and without ln(aa')), the integral
        I_sigma = int deta' c(eta, eta') [O_eta g_sigma(eta - eta')] u~0(eta')     (spatial delta done exactly)
    is computed by mpmath quadrature at eta0 = -0.1 (a = 10), H = 1, k = 0.7, for sigma = 2e-3, 1e-3, 5e-4,
    and Richardson-extrapolated to sigma -> 0 (two levels: the expansion contains only even powers of sigma).  It is compared with the three readings of ln(aa') O delta^4:
        L (literal): ln a O u~0 + O[ln a u~0],   S: 2 ln a O u~0,   R: O[2 ln a u~0].
    Expected: L agrees to ~1e-10 relative; S and R do not.

Part B (late-time solution of the full local equation; independent of the late-time series machinery)
    [d_t^2 + c H d_t + k^2/a^2] u~1 = Q(eta) u~0(eta), with Q from derived.local_source_Q (reading L) at
    sample values Delta c1 = 0.3, Delta c2 = -0.2, Delta c3 = 0.01, Delta c4 = 0.7, eps = 1/(16 pi^2), H = 1,
    k = 0.5, is solved exactly by Green-function quadrature (mpmath) at s = ln a = 30, 35, 40, and
    sqrt(2k) u~1 is fitted to A s^2 + B s + C.  Analytic (derived.late_u1_local):
        c = 1 (derived operator): A = -6 eps, B = Delta c3 + 45 eps/4;
        c = 3 (printed operator): A = -2 eps, B = Delta c3/3 + 13 eps/12.

Part C (separate pieces, c = 1): only Delta c4 -> u~1 tends to a constant (A = B = 0); only Delta c3 ->
    B = Delta c3 exactly (coefficient 1, positive sign).

Runtime: ~1-2 min.
"""
import sympy as sp
import mpmath as mp
import derived as dv
from printed_inputs import INPUTS, H, k, eps, Dc1, Dc2, Dc3, Dc4

mp.mp.dps = 40
eta, etap = dv.eta, dv.etap


# ---------------------------------------------------------------------------------------------
# Part A
# ---------------------------------------------------------------------------------------------
def part_A():
    print('Part A: mollified delta versus the readings L, S, R  (eta0 = -0.1, H = 1, k = 0.7)')
    Hn, kn = sp.Integer(1), sp.Rational(7, 10)
    sig = sp.Symbol('sigma', positive=True)
    gauss = sp.exp(-(eta - etap)**2/(2*sig**2))/(sig*sp.sqrt(2*sp.pi))
    u0p = sp.exp(-sp.I*kn*etap)/sp.sqrt(2*kn)
    u0 = sp.exp(-sp.I*kn*eta)/sp.sqrt(2*kn)
    lna = sp.log(-1/(Hn*eta))
    lnap = sp.log(-1/(Hn*etap))
    subsHk = {H: Hn, k: kn}
    e0 = sp.Rational(-1, 10)
    allok = True
    rows = []
    for name in ('box2', 'H2box', 'd0box', 'd0', 'H4', 'lap'):
        Okernel = dv.structure(name, gauss, INPUTS).subs(subsHk)          # O_eta acting on g_sigma(eta - eta')
        for withlog in (False, True):
            coef = (lna + lnap) if withlog else sp.Integer(1)
            integrand = sp.lambdify((etap, sig), (coef*Okernel*u0p).subs(eta, e0), 'mpmath')
            vals = []
            for sv in (mp.mpf('2e-3'), mp.mpf('1e-3'), mp.mpf('5e-4')):
                f = lambda ep: integrand(ep, sv)
                vals.append(mp.quad(f, mp.linspace(mp.mpf(e0) - 14*sv, mp.mpf(e0) + 14*sv, 15)))
            r1a = (4*vals[1] - vals[0])/3            # removes sigma^2
            r1b = (4*vals[2] - vals[1])/3
            rich = (16*r1b - r1a)/15                 # removes sigma^4
            OU = lambda F: dv.structure(name, F, INPUTS).subs(subsHk)
            if withlog:
                predL = (lna*OU(u0) + OU(lna*u0)).subs(eta, e0)
                predS = (2*lna*OU(u0)).subs(eta, e0)
                predR = OU(2*lna*u0).subs(eta, e0)
            else:
                predL = predS = predR = OU(u0).subs(eta, e0)
            pL, pS, pR = [mp.mpc(complex(sp.N(p, 30))) for p in (predL, predS, predR)]
            dL = abs(rich - pL)/max(abs(pL), mp.mpf('1e-30'))
            dS = abs(rich - pS)/max(abs(pS), mp.mpf('1e-30'))
            dR = abs(rich - pR)/max(abs(pR), mp.mpf('1e-30'))
            ok = dL < mp.mpf('1e-8')
            allok &= ok
            rows.append((name, withlog, rich, dL, dS, dR))
            print('   %-6s %-9s mollified %-46s rel.diff L %.1e  S %.1e  R %.1e'
                  % (name, 'ln(aa\')x' if withlog else '', mp.nstr(rich, 14), dL, dS, dR))
    print('   literal reading L reproduced for every structure:', allok)
    return allok


# ---------------------------------------------------------------------------------------------
# Part B / C
# ---------------------------------------------------------------------------------------------
def green_solve(Rfun, c, kk, s):
    """solve [d_t^2 + c H d_t + k^2/a^2] u = R (H = 1) with zero data at s = 0; value at s."""
    s = mp.mpf(s)
    eta_s = -mp.exp(-s)
    pts = mp.linspace(0, s, int(s) + 2)
    if c == 1:
        ker = lambda sp_: mp.sin(kk*(eta_s + mp.exp(-sp_)))/kk
        return mp.quad(lambda sp_: ker(sp_)*mp.exp(sp_)*Rfun(sp_), pts)
    y1 = lambda e: (1 + 1j*kk*e)*mp.exp(-1j*kk*e)
    y2 = lambda e: (1 - 1j*kk*e)*mp.exp(1j*kk*e)
    W = lambda e: 2j*kk**3*e**2
    def integrand(sp_):
        ep = -mp.exp(-sp_)
        return (y2(eta_s)*y1(ep) - y1(eta_s)*y2(ep))/W(ep)*mp.exp(sp_)*Rfun(sp_)
    return mp.quad(integrand, pts)


def fit_late(Q_expr, values, c, kk, s_list=(30, 35, 40)):
    Qn = Q_expr.subs(values)
    Qf = sp.lambdify(eta, Qn, 'mpmath')
    def Rfun(sv):
        e = -mp.exp(-sv)
        return Qf(e)*mp.exp(-1j*kk*e)/mp.sqrt(2*kk)
    us = [green_solve(Rfun, c, kk, sv) for sv in s_list]
    M = mp.matrix([[mp.mpf(sv)**2, sv, 1] for sv in s_list])
    sol = mp.lu_solve(M, mp.matrix(us)*mp.sqrt(2*kk))
    return sol


def part_B():
    print('Part B: full local source, exact solution, fit sqrt(2k) u~1 = A s^2 + B s + C at s = 30, 35, 40')
    Q = dv.local_source_Q(INPUTS, 'L')
    kk = mp.mpf('0.5')
    vals = {H: 1, k: sp.Rational(1, 2), Dc1: sp.Rational(3, 10), Dc2: sp.Rational(-1, 5), Dc3: sp.Rational(1, 100),
            Dc4: sp.Rational(7, 10), eps: 1/(16*sp.pi**2)}
    allok = True
    for c in (1, 3):
        sol = fit_late(Q, vals, c, kk)
        _, u1 = dv.late_u1_local(INPUTS, reading='L', c=c)
        An = complex(sp.N(u1.coeff(dv.L, 2).subs(vals), 25))
        Bn = complex(sp.N(u1.coeff(dv.L, 1).subs(vals), 25))
        dA, dB = abs(complex(sol[0]) - An), abs(complex(sol[1]) - Bn)
        ok = dA < 1e-9 and dB < 1e-9
        allok &= ok
        print('   c=%d  fit A = %s, B = %s' % (c, mp.nstr(sol[0], 12), mp.nstr(sol[1], 12)))
        print('        analytic A = %.12g, B = %.12g   |diff| = %.1e, %.1e   %s' % (An.real, Bn.real, dA, dB,
              'OK' if ok else 'MISMATCH'))
    return allok


def part_C():
    print('Part C: separate pieces, derived operator c = 1, k = 0.5')
    Q = dv.local_source_Q(INPUTS, 'L')
    kk = mp.mpf('0.5')
    base = {H: 1, k: sp.Rational(1, 2), eps: 0, Dc1: 0, Dc2: 0, Dc3: 0, Dc4: 0}
    v4 = dict(base); v4[Dc4] = sp.Rational(7, 10)
    v3 = dict(base); v3[Dc3] = sp.Rational(1, 100)
    s4 = fit_late(Q, v4, 1, kk)
    s3 = fit_late(Q, v3, 1, kk)
    ok4 = abs(s4[0]) < 1e-12 and abs(s4[1]) < 1e-12
    ok3 = abs(s3[0]) < 1e-12 and abs(s3[1] - mp.mpf('0.01')) < 1e-12
    print('   only Delta c4 = 0.7 : A = %s, B = %s  (falls off: %s)' % (mp.nstr(s4[0], 5), mp.nstr(s4[1], 5), ok4))
    print('   only Delta c3 = 0.01: A = %s, B = %s  (B = Delta c3: %s)' % (mp.nstr(s3[0], 5), mp.nstr(s3[1], 12), ok3))
    return ok4 and ok3


if __name__ == '__main__':
    import time
    t0 = time.time()
    rA = part_A()
    rB = part_B()
    rC = part_C()
    print('ALL OK' if (rA and rB and rC) else 'SOME CHECK FAILED', ' runtime %.1f s' % (time.time() - t0))
