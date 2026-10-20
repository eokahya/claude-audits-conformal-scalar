"""check_rescaled.py -- Task T02: the rescaled-frame ingredients.  A (62)/B (55)/C (12); conformal rescaling of the free CC
scalar; A (63) = B (32) = B (58) = B (175)-(176); the de Sitter CC equation for F(y); y = 4 sin^2(H l/2) (A (33));
the two readings of 'iDelta_cf' in A (49)-(50) / B (47)-(48).

Purpose
    Independent code checks for the sections "Rescaled frame" and "Notation clash" of chapter T02.

Checks
    (a) Box = a^-D d_mu(a^(D-2) eta^{mu nu} d_nu) = -a^-2 d0^2 - (D-2) H a^-1 d0 + a^-2 Lap, general D (plane wave
        e^{i k.x} g(eta), Lap -> -k^2); C (12) is its D = 4 value.
    (b) Conformal identity a^D (Box - xi Rhat)(a^(1-D/2) g) = a^(D/2-1) d^2 g, xi Rhat = D(D-2)H^2/4, general D.
    (c) The free CC Lagrangian: -1/2 a^(D-2) (d phi)^2 - 1/2 xi Rhat a^D phi^2 with phi = a^(1-D/2) phit equals
        -1/2 (d phit)^2 up to a total time derivative (Euler-Lagrange operator of the difference vanishes), general D.
    (d) Box F = xi Rhat F for F ~ y^(1-D/2), from Box f(y) = H^2[(4y-y^2) f'' + D(2-y) f'] (general D) and directly in
        explicit coordinates (D = 4, 5).
    (e) A (63): Gamma(D/2-1)/(4pi)^(D/2) (4/Dx^2)^(D/2-1) = (aa')^(D/2-1) N Gamma(D/2-1)(4/y)^(D/2-1), and = B (175),
        numerically at random points WITH the i delta prescription (mpmath; D = 4.3, 5, 3.7).
    (f) y = 4 sin^2(H l/2): with the flat-slicing embedding, 1 - y/2 = H^2 X.X' (= cos(H l) for spacelike pairs),
        numerically at random points (delta = 0).
    (g) Literal reading of A (49) / B (47) with iDelta_cf = (aa')^(D/2-1)F(y): D_B acting on it, away from
        coincidence, is NOT zero (explicit coordinates, D = 4 and D = 5, at a random point), whereas the reading
        iDelta_cf = F(y) gives zero (check_series.py).  The difference is D_B[((aa')^(D/2-1) - 1) F].

Expected result
    (a)-(f) True / differences ~ 1e-25; (g) a nonzero residual.
Runtime
    about 10 s.
"""
import random
import sympy as sp
import mpmath as mp

D, H, k = sp.symbols('D H k', positive=True)
eta = sp.Symbol('eta', negative=True)
a = -1/(H*eta)
g = sp.Function('g')(eta)
xiR = D*(D - 2)*H**2/4

print('== (a) Box in conformal coordinates, general D ==')
# plane wave: phi = g(eta) e^{i k.x}; Lap -> -k^2.  a^-D d_mu(a^(D-2) eta^{mu nu} d_nu phi) / e^{ikx}:
box = (-sp.diff(a**(D - 2)*sp.diff(g, eta), eta) - a**(D - 2)*k**2*g)/a**D
target = -sp.diff(g, eta, 2)/a**2 - (D - 2)*H/a*sp.diff(g, eta) - k**2*g/a**2
print('  A (62)/B (55):', sp.simplify(box - target) == 0, '  C (12) = D->4 value:',
      sp.simplify(target.subs(D, 4) - (-sp.diff(g, eta, 2) - 2*a*H*sp.diff(g, eta) - k**2*g)/a**2) == 0)

print('== (b) a^D (Box - xi Rhat)(a^(1-D/2) g) = a^(D/2-1) d^2 g, general D ==')
phi = a**(1 - D/2)*g
boxphi = (-sp.diff(a**(D - 2)*sp.diff(phi, eta), eta) - a**(D - 2)*k**2*phi)/a**D
lhs = a**D*(boxphi - xiR*phi)
rhs = a**(D/2 - 1)*(-sp.diff(g, eta, 2) - k**2*g)
print('  identity:', sp.simplify(sp.expand(lhs - rhs)) == 0)
print('  xi Rhat with xi=(D-2)/(4(D-1)), Rhat=D(D-1)H^2:', sp.simplify((D - 2)/(4*(D - 1))*D*(D - 1)*H**2 - xiR) == 0)

print('== (c) free CC Lagrangian is conformal up to a total derivative (time dependence) ==')
gt = sp.Function('pt')(eta)
ph = a**(1 - D/2)*gt
Lphys = -sp.Rational(1, 2)*a**(D - 2)*(-sp.diff(ph, eta)**2) - sp.Rational(1, 2)*xiR*a**D*ph**2
Lresc = -sp.Rational(1, 2)*(-sp.diff(gt, eta)**2)
diff = sp.expand(Lphys - Lresc)
EL = sp.diff(diff, gt) - sp.diff(sp.diff(diff, sp.diff(gt, eta)), eta)
print('  Euler-Lagrange operator of (L_phys - L_resc):', sp.simplify(EL))
print('  spatial-gradient part: a^(D-2) (a^(1-D/2))^2 =', sp.simplify(a**(D - 2)*a**(2 - D)))

print('== (d) Box F = xi Rhat F, F ~ y^(1-D/2) ==')
y = sp.Symbol('y', positive=True)
Fy = y**(1 - D/2)
boxF = H**2*((4*y - y**2)*sp.diff(Fy, y, 2) + D*(2 - y)*sp.diff(Fy, y))
print('  y-form, general D:', sp.simplify(boxF - xiR*Fy) == 0)
for Dv in (4, 5):
    X = sp.symbols(f'X1:{Dv}', real=True); Y = sp.symbols(f'Y1:{Dv}', real=True)
    t0, s0 = sp.symbols('t0 s0', negative=True)
    aX, aY = -1/(H*t0), -1/(H*s0)
    yv = aX*aY*H**2*(sum((X[i] - Y[i])**2 for i in range(Dv - 1)) - (t0 - s0)**2)
    F = yv**(1 - sp.Rational(Dv, 2))
    coords = (t0,) + X
    sgn = [-1] + [1]*(Dv - 1)
    bx = sum(sp.diff(aX**(Dv - 2)*sgn[m]*sp.diff(F, coords[m]), coords[m]) for m in range(Dv))/aX**Dv
    pt = {t0: -sp.Rational(3, 7), s0: -sp.Rational(5, 11), H: sp.Rational(4, 5)}
    pt.update({X[i]: sp.Rational(i + 2, 3) for i in range(Dv - 1)}); pt.update({Y[i]: sp.Rational(1, i + 5) for i in range(Dv - 1)})
    val = sp.nsimplify(sp.simplify((bx - Dv*(Dv - 2)*H**2/4*F).subs(pt)))
    print(f'  explicit coordinates D={Dv}: (Box - xi Rhat) F at a rational point =', val)

print('== (e) A (63) = B (32) = B (58) = B (175), with the i delta prescription ==')
mp.mp.dps = 30
random.seed(2)
for Dn in ('4.3', '5', '3.7'):
    Dm = mp.mpf(Dn); worst = 0
    for _ in range(6):
        Hn = mp.mpf(random.uniform(0.3, 2)); e1 = -mp.mpf(random.uniform(0.1, 3)); e2 = -mp.mpf(random.uniform(0.1, 3))
        r = mp.mpf(random.uniform(0, 3)); dl = mp.mpf(random.choice(['1e-3', '0.05', '0.3']))
        a1, a2 = -1/(Hn*e1), -1/(Hn*e2)
        Dx2 = r**2 - (abs(e1 - e2) - 1j*dl)**2
        yv = a1*a2*Hn**2*Dx2
        lhs = mp.gamma(Dm/2 - 1)/(4*mp.pi)**(Dm/2)*(4/Dx2)**(Dm/2 - 1)
        mid = (a1*a2)**(Dm/2 - 1)*Hn**(Dm - 2)/(4*mp.pi)**(Dm/2)*mp.gamma(Dm/2 - 1)*(4/yv)**(Dm/2 - 1)
        flat = mp.gamma(Dm/2 - 1)/(4*mp.pi**(Dm/2))/Dx2**(Dm/2 - 1)
        worst = max(worst, abs(lhs - mid)/abs(lhs), abs(lhs - flat)/abs(lhs))
    print(f'  D={Dn}: max relative difference over 6 random points (first = second = B(175) form):', mp.nstr(worst, 3))
print('  Im y >= 0 for delta > 0 (Feynman):', all(mp.im(-(abs(mp.mpf(t)) - 1j*mp.mpf('0.1'))**2) >= 0 for t in ('-2', '0', '1.5')))

print('== (f) y = 4 sin^2(H l/2):  1 - y/2 = H^2 X.X\' (flat-slicing embedding) ==')
def emb(eta_, xs, Hn):
    av = -1/(Hn*eta_); t = mp.log(av)/Hn; r2 = sum(xx**2 for xx in xs)
    X0 = mp.sinh(Hn*t)/Hn + Hn/2*mp.e**(Hn*t)*r2
    XD = mp.cosh(Hn*t)/Hn - Hn/2*mp.e**(Hn*t)*r2
    return [X0] + [mp.e**(Hn*t)*xx for xx in xs] + [XD]
worst = 0
for _ in range(6):
    Hn = mp.mpf(random.uniform(0.3, 2)); e1, e2 = -mp.mpf(random.uniform(0.2, 3)), -mp.mpf(random.uniform(0.2, 3))
    x1 = [mp.mpf(random.uniform(-2, 2)) for _ in range(3)]; x2 = [mp.mpf(random.uniform(-2, 2)) for _ in range(3)]
    P, Q = emb(e1, x1, Hn), emb(e2, x2, Hn)
    dot = -P[0]*Q[0] + sum(P[i]*Q[i] for i in range(1, 5))
    yv = (1/(Hn*e1))*(1/(Hn*e2))*Hn**2*(sum((x1[i] - x2[i])**2 for i in range(3)) - (e1 - e2)**2)
    worst = max(worst, abs(1 - yv/2 - Hn**2*dot))
print('  max |1 - y/2 - H^2 X.X\'| over 6 random pairs (D=4):', mp.nstr(worst, 3))

print('== (g) literal reading iDelta_cf = (aa\')^(D/2-1) F(y) in A (49)/B (47): D_B residual away from coincidence ==')
for Dv in (4, 5):
    X = sp.symbols(f'X1:{Dv}', real=True); Y = sp.symbols(f'Y1:{Dv}', real=True)
    t0, s0 = sp.symbols('t0 s0', negative=True)
    aX, aY = -1/(H*t0), -1/(H*s0)
    yv = aX*aY*H**2*(sum((X[i] - Y[i])**2 for i in range(Dv - 1)) - (t0 - s0)**2)
    Nn = H**(Dv - 2)/(4*sp.pi)**sp.Rational(Dv, 2)
    F = Nn*sp.gamma(sp.Rational(Dv, 2) - 1)*(4/yv)**(sp.Rational(Dv, 2) - 1)
    Gdiff = ((aX*aY)**(sp.Rational(Dv, 2) - 1) - 1)*F                 # literal minus correct
    coords = (t0,) + X
    sgn = [-1] + [1]*(Dv - 1)
    DA = sum(sp.diff(aX**(Dv - 2)*sgn[m]*sp.diff(Gdiff, coords[m]), coords[m]) for m in range(Dv))
    DB = DA - (Dv - 2)*H**2*aX**Dv*Gdiff
    pt = {t0: -sp.Rational(3, 7), s0: -sp.Rational(5, 11), H: sp.Rational(4, 5)}
    pt.update({X[i]: sp.Rational(i + 2, 3) for i in range(Dv - 1)}); pt.update({Y[i]: sp.Rational(1, i + 5) for i in range(Dv - 1)})
    print(f'  D={Dv}: D_B[iDelta_B(literal)] at a rational point = {sp.N(DB.subs(pt), 8)}  (correct reading: 0)')
