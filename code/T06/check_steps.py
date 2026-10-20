"""
check_steps.py -- T06: step-by-step checks of the intermediate results of the
derivation of Table VI (notes, section T06), each by brute force in explicit
coordinates (D = 4 and 5, Cartesian; 30 digits; f = y^s with generic s).

Checked
  (S1) Eq. (74) with rho = sigma = alpha = beta = 0 (the temporal case used here),
       and one mixed case (rho,sigma,alpha,beta) = (0,1,0,2), for F = y^p, A = y^q.
  (S2) d0^2 = -a^2 Box - (D-2) H a d0 + Lap  (from (62)).
  (S3) Box' f(y) = Box f(y) and Box f(y) = H^2[(4y - y^2) f'' + D(2 - y) f'].
  (S4) (I.84), (I.86), (I.88) for f = y^s.
  (S5) The six groups (1)-(6) of d0^2 d0'^2 g in their reduced forms (notes,
       Eqs. (T06.g1)-(T06.g6)), and their sum == d0^2 d0'^2 g.
  (S6) R/H^4 = m^2 P + m n Q + n^2 S with the printed P, Q, S polynomials, and
       u f = -(D-1)/2 I[f] + Lap I^2[f]/(4 a a' H^2)   (Eq. (79) with (61)),
       n = m (u - y + 2)   (u = a a' H^2 ||Delta x||^2).
  (S7) Kernel relation explaining printed-vs-derived differences:
       gamma2[f] = gamma1[(2 - y) f - (D-1)/2 I[f]] + eps1[I^2[f]/4].

Expected result: every line prints True.  Runtime ~1 min.
"""
import sympy as sp
from iops import Y, powint

R = sp.Rational
H = sp.Symbol('H', positive=True)
DIG = 30


def frame(Dv):
    t, tp = sp.symbols('t tp', negative=True)
    xs = sp.symbols('x1:%d' % Dv, real=True)
    zs = sp.symbols('z1:%d' % Dv, real=True)
    a, ap = -1/(H*t), -1/(H*tp)
    r2 = sum((x - z)**2 for x, z in zip(xs, zs))
    yc = a*ap*H**2*(r2 - (t - tp)**2)
    lap = lambda e: sum(sp.diff(e, x, 2) for x in xs)
    lapp = lambda e: sum(sp.diff(e, z, 2) for z in zs)
    box = lambda e: -sp.diff(e, t, 2)/a**2 - (Dv - 2)*H/a*sp.diff(e, t) + lap(e)/a**2
    boxp = lambda e: -sp.diff(e, tp, 2)/ap**2 - (Dv - 2)*H/ap*sp.diff(e, tp) + lapp(e)/ap**2
    pt = {H: R(11, 10), t: -R(5, 7), tp: -R(13, 7)}
    for i, x in enumerate(xs):
        pt[x] = R(3 + 2*i, 5)
    for i, z in enumerate(zs):
        pt[z] = -R(2 + i, 7)
    pt = {k: sp.Float(v, 50) for k, v in pt.items()}
    return dict(t=t, tp=tp, xs=xs, zs=zs, a=a, ap=ap, y=yc, r2=r2, lap=lap, box=box, boxp=boxp, pt=pt)


def close(e1, e2, fr):
    v1, v2 = sp.sympify(e1).evalf(DIG, subs=fr['pt']), sp.sympify(e2).evalf(DIG, subs=fr['pt'])
    return abs(v1 - v2) <= 1e-24*max(1, abs(v1))


sv, p, q = R(-37, 100), -R(83, 100), R(29, 100)
for Dv in (4, 5):
    fr = frame(Dv)
    t, tp, a, ap, yc, lap, box = fr['t'], fr['tp'], fr['a'], fr['ap'], fr['y'], fr['lap'], fr['box']
    xs, zs = fr['xs'], fr['zs']
    Fy, Ay = Y**p, Y**q
    FY = lambda f: f.subs(Y, yc)
    In = lambda h, k: powint(h, k)
    print(f'===== D = {Dv} =====')
    # (S1) Eq. (74), temporal and one mixed case
    dA = lambda k: sp.diff(Ay, Y, k)
    Fp = sp.diff(Fy, Y)
    J1 = In(Fp*dA(1), 1) + In(Fp*dA(2), 2) + In(Fp*dA(3), 3)
    J2 = In(Fp*dA(2), 1) + In(Fp*dA(3), 2)
    J3 = In(Fp*dA(3), 1)
    g4 = In(Fy*dA(4), 4)
    def eq74(r_, s_, al, be):
        X = lambda i: [t, *xs][i]
        Xp = lambda i: [tp, *zs][i]
        d = lambda e, *v: sp.diff(e, *v) if v else e
        yy = lambda *v: d(yc, *v)
        lhs = FY(Fy)*sp.diff(FY(Ay), X(r_), X(s_), Xp(al), Xp(be))
        A3 = (4*sp.Rational(1, 4)*(yy(X(r_))*yy(X(s_), Xp(al))*yy(Xp(be)) + yy(X(r_))*yy(X(s_), Xp(be))*yy(Xp(al))
                                    + yy(X(s_))*yy(X(r_), Xp(al))*yy(Xp(be)) + yy(X(s_))*yy(X(r_), Xp(be))*yy(Xp(al)))
              + yy(X(r_))*yy(X(s_))*yy(Xp(al), Xp(be)) + yy(Xp(al))*yy(Xp(be))*yy(X(r_), X(s_)))
        A2 = (yy(X(r_))*yy(X(s_), Xp(al), Xp(be)) + yy(X(s_))*yy(X(r_), Xp(al), Xp(be))
              + yy(Xp(al))*yy(Xp(be), X(r_), X(s_)) + yy(Xp(be))*yy(Xp(al), X(r_), X(s_))
              + yy(X(r_), X(s_))*yy(Xp(al), Xp(be))
              + yy(X(r_), Xp(al))*yy(Xp(be), X(s_)) + yy(X(r_), Xp(be))*yy(Xp(al), X(s_)))
        rhs = (sp.diff(FY(g4), X(r_), X(s_), Xp(al), Xp(be)) + yy(X(r_), X(s_), Xp(al), Xp(be))*FY(J1)
               + A2*FY(J2) + A3*FY(J3))
        return close(lhs, rhs, fr)
    print('(S1) Eq.(74) temporal (0,0,0,0):', eq74(0, 0, 0, 0), '  mixed (0,1,0,2):', eq74(0, 1, 0, 2))
    # (S2), (S3)
    fy = FY(Y**sv)
    print('(S2) d0^2 = -a^2 Box - (D-2)Ha d0 + Lap :', close(sp.diff(fy, t, 2), -a**2*box(fy) - (Dv - 2)*H*a*sp.diff(fy, t) + lap(fy), fr))
    Bf = H**2*FY((4*Y - Y**2)*sp.diff(Y**sv, Y, 2) + Dv*(2 - Y)*sp.diff(Y**sv, Y))
    print('(S3) Box f = H^2[(4y-y^2)f\'\'+D(2-y)f\'] :', close(box(fy), Bf, fr), "   Box' f = Box f :", close(fr['boxp'](fy), Bf, fr))
    # (S4)
    fI = FY(powint(Y**sv, 1)); fp = FY(sp.diff(Y**sv, Y))
    d0 = lambda e: sp.diff(e, t); d0p = lambda e: sp.diff(e, tp)
    print('(S4) (I.84):', close(d0(fy) + d0p(fy), H*(a + ap)*yc*fp, fr),
          ' (I.86):', close(ap*d0(fy) + a*d0p(fy), -(Dv - 1)*H*a*ap*fy + lap(fI)/(2*H), fr),
          ' (I.88):', close(a*d0(fy) + ap*d0p(fy), H*(a + ap)**2*yc*fp + (Dv - 1)*H*a*ap*fy - lap(fI)/(2*H), fr))
    # (S5) six groups for g = y^s
    g = Y**sv
    gy, gpy, gppy, Igy = FY(g), FY(sp.diff(g, Y)), FY(sp.diff(g, Y, 2)), FY(powint(g, 1))
    Gy = (4*Y - Y**2)*sp.diff(g, Y, 2) + Dv*(2 - Y)*sp.diff(g, Y)
    IG = FY(powint(sp.expand(Gy), 1))
    m, n = a*ap, a**2 + ap**2
    c = Dv - 2
    lhs_groups = {
        1: a**2*ap**2*box(fr['boxp'](gy)),
        2: c*H*(a**2*ap*d0p(box(gy)) + a*ap**2*d0(fr['boxp'](gy))),
        3: -(a**2*box(lap(gy)) + ap**2*lap(fr['boxp'](gy))),
        4: c**2*H**2*a*ap*sp.diff(gy, t, tp),
        5: -c*H*(a*d0(lap(gy)) + ap*d0p(lap(gy))),
        6: lap(lap(gy)),
    }
    red = {
        1: m**2*box(box(gy)),
        2: -(Dv - 1)*c*m**2*H**2*box(gy) + R(1, 2)*c*m*H**2*lap(IG),
        3: -n*lap(box(gy)),
        4: R(1, 2)*c**2*(m*n*H**4*FY(Y*sp.diff(g, Y)) + m*(a + ap)**2*H**4*FY(Y*sp.diff(Y*sp.diff(g, Y), Y) + c*Y*sp.diff(g, Y))
                          + m*n*H**2*box(gy) + (Dv - 1)*c*m**2*H**4*gy - R(1, 2)*c*m*H**2*lap(Igy) - 2*m*H**2*lap(gy)),
        5: -c*(a + ap)**2*H**2*lap(FY(Y*sp.diff(g, Y))) - (Dv - 1)*c*m*H**2*lap(gy) + R(1, 2)*c*lap(lap(Igy)),
        6: lap(lap(gy)),
    }
    oks = [close(lhs_groups[k], red[k], fr) for k in range(1, 7)]
    print('(S5) groups (1)-(6) reduced forms:', oks, '  sum == d0^2 d0\'^2 g:',
          close(sum(lhs_groups.values()), sp.diff(gy, t, 2, tp, 2), fr))
    # (S6)
    s_ = yc - 2
    Y1, Y1p = sp.diff(yc, t), sp.diff(yc, tp)
    Y2, Y2p, Y11 = sp.diff(yc, t, 2), sp.diff(yc, tp, 2), sp.diff(yc, t, tp)
    Y21, Y12, Y22 = sp.diff(yc, t, 2, tp), sp.diff(yc, t, tp, 2), sp.diff(yc, t, 2, tp, 2)
    K2 = 2*Y1*Y12 + 2*Y1p*Y21 + Y2*Y2p + 2*Y11**2
    K3 = 4*Y1*Y1p*Y11 + Y1**2*Y2p + Y1p**2*Y2
    tests = [(Y22, 4*s_, 4, 0), (K2, 14*s_**2 - 12, 32*s_, 24), (K3, 8*s_**3 + 16*s_, 26*s_**2 + 40, 24*s_)]
    print('(S6) R projections [Y22, K2, K3]:', [close(e, H**4*(m**2*P + m*n*Q + n**2*S), fr) for e, P, Q, S in tests])
    u = a*ap*H**2*fr['r2']
    print('     n = m(u - y + 2):', close(n, m*(u - yc + 2), fr),
          '   (79): u f = -(D-1)/2 I[f] + Lap I^2[f]/(4aa\'H^2):',
          close(u*fy, -R(Dv - 1, 2)*fI + lap(FY(powint(Y**sv, 2)))/(4*a*ap*H**2), fr))
    # (S7)
    print('(S7) kernel: gamma2 f = gamma1[(2-y)f-(D-1)/2 I f] + eps1[I^2 f/4]:',
          close(m*n*H**4*fy, m**2*H**4*((2 - yc)*fy - R(Dv - 1, 2)*fI) + m*H**2*lap(FY(powint(Y**sv, 2)))/4, fr))
