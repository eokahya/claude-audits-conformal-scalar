"""check_mode_equation.py -- symbolic checks of the mode equations, Paper C (23)-(27), footnote 1, and of the
physical-frame equations A (130), (133), B (2), (177).

Checks (SymPy, exact)
  1. C (24)-(26): with Phi~1 = u~1(eta) e^{ik.x}, eta^{mu nu} d_mu d_nu Phi~1 = (-u~1'' - k^2 u~1) e^{ik.x}.
  2. C (27): change of variable t = -ln(-H eta)/H.  For six test functions f(t),
         (-d_eta^2 - k^2) f = -a^2 [f'' + H f' + (k^2/a^2) f]          (derived operator)
     and the difference to the printed operator d_t^2 + 3H d_t + k^2/a^2 is -2 a^2 H f' (nonzero).
  3. Tree mode C (23): u~0 = e^{-ik eta}/sqrt(2k) solves the zeroth-order equation; it is annihilated by the
     derived operator d_t^2 + H d_t + k^2/a^2, but NOT by the printed operator (residual -2ikH u~0/a).
  4. Frames: u = u~/a.  [d_t^2 + H d_t + k^2/a^2](a u) = a [d_t^2 + 3H d_t + 2H^2 + k^2/a^2] u (D = 4), and
     general D with u~ = a^{(D-2)/2} u:  a^p [d_t^2 + (D-1) H d_t + D(D-2)H^2/4 + k^2/a^2] u.
     The original-frame operator a^{-D}[d_mu(a^{D-2} d^mu) - xi R a^D] on a plane wave equals
     -[d_t^2 + (D-1)H d_t + k^2/a^2 + xi R], xi R = D(D-2)H^2/4 (= 2H^2 at D = 4).
  5. A (130) / B (177): with phi = phi~/a and a local test kernel M~^2 = m(eta) delta^4 (rescaled frame),
     a^4 (Box - R/6) phi - int (a a') M~^2 phi' = a [d^2 phi~ - m phi~]   (equivalent to C (20)),
     while the printed form  a^4 Box phi - (1/6) R phi - ...  differs by 2H^2 (a^4 - 1) phi~/a.
  6. A (133) and B (2): u_A = sqrt(1/2k) exp[-ik int_t^{t_i} dt'/a]/a and u_B = sqrt(1/2k) exp[-ik int_{t_i}^t
     dt'/a]/a.  u_B = e^{ik eta_i} u~0/a (positive frequency, Wronskian a^2(u u*' - u' u*) = +i);
     u_A = e^{-ik eta_i} conj(u~0)/a (negative frequency, Wronskian -i).

Expected result: all checks print True.   Runtime: ~10 s.
"""
import sympy as sp

H, k = sp.symbols('H k', positive=True)
eta = sp.Symbol('eta', negative=True)
t = sp.Symbol('t', real=True)
D = sp.Symbol('D', positive=True)
lam = sp.Symbol('lambda')


def a_of(e):
    return -1/(H*e)


a = a_of(eta)
t_of_eta = -sp.log(-H*eta)/H
eta_of_t = -sp.exp(-H*t)/H


def in_t(expr):
    """express an eta-expression through t"""
    return sp.simplify(expr.subs(eta, eta_of_t))


def check1():
    x1, x2, x3 = sp.symbols('x1 x2 x3', real=True)
    k1, k2, k3 = sp.symbols('k1 k2 k3', real=True)
    u = sp.Function('u')
    phase = sp.exp(sp.I*(k1*x1 + k2*x2 + k3*x3))
    Phi = u(eta)*phase
    box_flat = -sp.diff(Phi, eta, 2) + sp.diff(Phi, x1, 2) + sp.diff(Phi, x2, 2) + sp.diff(Phi, x3, 2)
    res = sp.simplify(box_flat/phase - (-sp.diff(u(eta), eta, 2) - (k1**2 + k2**2 + k3**2)*u(eta)))
    print('1. d^2 Phi~1 = (-u~1\'\' - k^2 u~1) e^{ik.x}:', res == 0)
    return res == 0


def check2():
    tests = [t**2, sp.exp(3*H*t), sp.sin(H*t), t*sp.exp(-H*t), sp.exp(H*t)*t, sp.log(1 + sp.exp(H*t))]
    ok = True
    print('2. physical-time form of (-d_eta^2 - k^2):')
    for f in tests:
        g = f.subs(t, t_of_eta)                      # f(t(eta))
        conf = -sp.diff(g, eta, 2) - k**2*g
        conf_t = in_t(conf)
        a_t = sp.exp(H*t)
        derived = -a_t**2*(sp.diff(f, t, 2) + H*sp.diff(f, t) + k**2/a_t**2*f)
        printed = -a_t**2*(sp.diff(f, t, 2) + 3*H*sp.diff(f, t) + k**2/a_t**2*f)
        d1 = sp.simplify(conf_t - derived)
        d3 = sp.simplify(conf_t - printed - (2*a_t**2*H*sp.diff(f, t)))
        ok &= (d1 == 0) and (d3 == 0)
        print('   f = %-22s  conf - (-a^2[f\'\'+Hf\'+k^2f/a^2]) = %s ;  conf - (-a^2[f\'\'+3Hf\'+k^2f/a^2]) = 2 a^2 H f\' : %s'
              % (str(f), d1, d3 == 0))
    print('   => derived operator  d_t^2 + H d_t + k^2/a^2, source prefactor -1/a^2:', ok)
    return ok


def check3():
    u0 = sp.exp(-sp.I*k*eta)/sp.sqrt(2*k)
    ok_conf = sp.simplify(-sp.diff(u0, eta, 2) - k**2*u0) == 0
    W = sp.simplify(u0*sp.conjugate(sp.diff(u0, eta)) - sp.diff(u0, eta)*sp.conjugate(u0))
    # d_t = (1/a) d_eta
    dt = lambda f: sp.diff(f, eta)/a
    der = sp.simplify(dt(dt(u0)) + H*dt(u0) + k**2/a**2*u0)
    pri = sp.simplify(dt(dt(u0)) + 3*H*dt(u0) + k**2/a**2*u0)
    late = sp.limit(u0, eta, 0, '-')
    print('3. tree mode: (-d_eta^2-k^2)u~0 = 0:', ok_conf, '; Wronskian =', W, '; late-time value', late)
    print('   derived operator on u~0 :', der, ';  printed operator on u~0 :', sp.simplify(pri/u0), '* u~0')
    ok = ok_conf and W == sp.I and der == 0 and sp.simplify(pri/u0 - (-2*sp.I*k*H/a)) == 0
    print('   =>', ok)
    return ok


def check4():
    u = sp.Function('u')
    a_t = sp.exp(H*t)
    lhs = sp.diff(a_t*u(t), t, 2) + H*sp.diff(a_t*u(t), t) + k**2/a_t**2*(a_t*u(t))
    rhs = a_t*(sp.diff(u(t), t, 2) + 3*H*sp.diff(u(t), t) + 2*H**2*u(t) + k**2/a_t**2*u(t))
    ok4 = sp.simplify(lhs - rhs) == 0
    p = (D - 2)/2
    lhsD = sp.diff(a_t**p*u(t), t, 2) + H*sp.diff(a_t**p*u(t), t) + k**2/a_t**2*(a_t**p*u(t))
    rhsD = a_t**p*(sp.diff(u(t), t, 2) + (D - 1)*H*sp.diff(u(t), t) + D*(D - 2)/4*H**2*u(t) + k**2/a_t**2*u(t))
    okD = sp.simplify(sp.expand(lhsD - rhsD)) == 0
    # original-frame operator on exp(lambda t) e^{ik.x}, divided by -a^D
    xi = (D - 2)/(4*(D - 1))
    R = D*(D - 1)*H**2
    f = a**(lam/H)
    orig = (sp.diff(a**(D - 2)*(-1)*sp.diff(f, eta), eta) + a**(D - 2)*(-k**2)*f - xi*R*a**D*f)/(-a**D*f)
    target = lam**2 + (D - 1)*H*lam + k**2/a**2 + D*(D - 2)*H**2/4
    okO = sp.simplify(sp.expand(sp.simplify(orig) - target)) == 0
    print('4. frames: D=4 identity:', ok4, '; general-D identity:', okD, '; original-frame operator = -[d_t^2+(D-1)Hd_t+k^2/a^2+xiR]:', okO,
          '; xi R at D=4 =', sp.simplify((xi*R).subs(D, 4)))
    return ok4 and okD and okO


def check5():
    F = sp.Function('F')       # phi~ factor of a plane wave
    m = sp.Function('m')       # local rescaled-frame kernel M~^2 = m(eta) delta^4
    phi = F(eta)/a
    box = lambda f: (-sp.diff(f, eta, 2) - 2*a*H*sp.diff(f, eta) - k**2*f)/a**2
    R = 12*H**2
    # original-frame SK equation with M^2_orig = a a' M~^2  ->  int (a a') m delta^4 phi' = a^2 m phi
    lhs_correct = a**4*box(phi) - R/6*a**4*phi - a**2*m(eta)*phi
    rescaled = a*(-sp.diff(F(eta), eta, 2) - k**2*F(eta) - m(eta)*F(eta))
    ok = sp.simplify(sp.expand(lhs_correct - rescaled)) == 0
    lhs_printed = a**4*box(phi) - R/6*phi - a**2*m(eta)*phi
    diff = sp.simplify(sp.expand(lhs_printed - lhs_correct))
    print('5. A (130)/B (177): a^4(Box - R/6)phi - int aa\'M~^2 phi\' = a[d^2 phi~ - m phi~] :', ok)
    print('   printed (R phi/6 without a^4) minus correct =', sp.factor(diff), ' (= 2H^2(a^4-1) phi~/a)')
    return ok and sp.simplify(diff - 2*H**2*(a**4 - 1)*F(eta)/a) == 0


def check6():
    ti = sp.Symbol('t_i', real=True)
    tp = sp.Symbol('tp', real=True)
    a_t = lambda tt: sp.exp(H*tt)
    I_B = sp.integrate(1/a_t(tp), (tp, ti, t))           # int_{t_i}^t dt'/a = eta - eta_i
    I_A = sp.integrate(1/a_t(tp), (tp, t, ti))           # int_t^{t_i} dt'/a = eta_i - eta
    eta_t = -sp.exp(-H*t)/H
    eta_i = -sp.exp(-H*ti)/H
    okI = sp.simplify(I_B - (eta_t - eta_i)) == 0 and sp.simplify(I_A - (eta_i - eta_t)) == 0
    uB = sp.exp(-sp.I*k*I_B)/(sp.sqrt(2*k)*a_t(t))
    uA = sp.exp(-sp.I*k*I_A)/(sp.sqrt(2*k)*a_t(t))
    u0_over_a = sp.exp(-sp.I*k*eta_t)/(sp.sqrt(2*k)*a_t(t))
    ratioB = sp.simplify(uB/u0_over_a)
    ratioA = sp.simplify(uA/sp.conjugate(u0_over_a))
    # Wronskians in conformal time: a^2 (u du*/deta - du/deta u*),  d/deta = a d/dt
    def wr(u):
        du = a_t(t)*sp.diff(u, t)
        return sp.simplify(a_t(t)**2*(u*sp.conjugate(du) - du*sp.conjugate(u)))
    WB, WA = wr(uB), wr(uA)
    print('6. int_{t_i}^t dt\'/a = eta - eta_i and int_t^{t_i} = eta_i - eta:', okI)
    print('   B (2): u_B / (u~0/a) =', ratioB, ' (constant phase);  Wronskian =', WB)
    print('   A (133): u_A / conj(u~0/a) =', ratioA, ' (constant phase);  Wronskian =', WA, ' -> negative frequency')
    ok = okI and sp.simplify(sp.diff(ratioB, t)) == 0 and sp.simplify(sp.diff(ratioA, t)) == 0 \
        and WB == sp.I and WA == -sp.I
    return ok


if __name__ == '__main__':
    import time
    t0 = time.time()
    res = [check1(), check2(), check3(), check4(), check5(), check6()]
    print('results:', res)
    print('ALL OK' if all(res) else 'SOME CHECK FAILED', ' runtime %.1f s' % (time.time() - t0))
