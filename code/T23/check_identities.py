"""check_identities.py -- checks of the identities that T23 uses as inputs: (148)-(150), and the local
coefficients of (145)-(146) re-derived from (138), (140)-(142).

Purpose
    (A) (148), (149), (150) for symbolic n and D, on a test function phi(t, x1, x2) with a = -1/(H t).
    (B) The pointwise part of (138), Box f(y) = H^2[(4y-y^2) f'' + D(2-y) f'] (y != 0), against the explicit
        conformal-coordinate Box acting on f(y), y = a a' H^2 [ |dx|^2 - (t-t')^2 ], for two concrete
        profiles at a random point, with D = 3 and D = 4 (the test geometry has D-1 spatial coordinates).
    (C) (140) and (141) pointwise (y != 0), from (B).
    (D) The delta coefficients: residue rule of (138) applied to (4/y)^{D/2-1} gives (142); (142) and (141)
        give the pole term of (143)-(144); 4^{2-D} gives (145); (140) with (145) gives the local part of
        (146); and N K / U = 4/(D-2)^2 (N, K, U as in printed_inputs.py).
Expected result: all lines True.   Runtime: about 20 s.
"""
import sympy as sp

D, n = sp.symbols('D n')
H = sp.Symbol('H', positive=True)
t = sp.Symbol('t', negative=True)
x1, x2 = sp.symbols('x1 x2', real=True)
a = -1/(H*t)
phi = sp.Function('phi')(t, x1, x2)
lap = lambda f: sp.diff(f, x1, 2) + sp.diff(f, x2, 2)
box = lambda f: -sp.diff(f, t, 2)/a**2 - (D - 2)*H/a*sp.diff(f, t) + lap(f)/a**2

def zero(e):
    return sp.simplify(sp.expand(sp.powsimp(sp.expand(e), force=True))) == 0

print('== (A) (148)-(150) on a test function, symbolic n and D ==')
an = a**n
lhs148 = box(an*phi)
rhs148 = an*(box(phi) - (n**2 + n*(D - 1))*H**2*phi - 2*n*H/a*sp.diff(phi, t))
print('  (148):', zero(lhs148 - rhs148))
lhs149 = box(box(an*phi))
rhs149 = an*(box(box(phi)) - 2*n*(3*n + D - 1)*H**2*box(phi) - 4*n*H/a*sp.diff(box(phi), t)
             + 4*n**3*H**3/a*sp.diff(phi, t) + 4*n*(n - 1)*H**2/a**2*lap(phi) + n**2*(n + D - 1)**2*H**4*phi)
print('  (149):', zero(lhs149 - rhs149))
lhs150 = box(an*sp.diff(phi, t))
rhs150 = an*(box(sp.diff(phi, t)) - n*(n + D - 1)*H**2*sp.diff(phi, t) - 2*n*H/a*sp.diff(phi, t, 2))
print('  (150):', zero(lhs150 - rhs150))

print('== (B) pointwise part of (138) ==')
# The pointwise formula depends on the number of spatial dimensions (Lap |dx|^2 = 2(D-1)), so the test
# geometry must have D-1 spatial coordinates: D = 3 (x1, x2) and D = 4 (x1, x2, x3).
Y = sp.Symbol('Y')
for Dn, xs, ys in ((3, (x1, x2), sp.symbols('y1 y2', real=True)),
                   (4, (x1, x2, sp.Symbol('x3', real=True)), sp.symbols('y1 y2 y3', real=True))):
    tp = sp.Symbol('tp', real=True)
    ap = -1/(H*tp)
    lapn = lambda F: sum(sp.diff(F, xi, 2) for xi in xs)
    boxn = lambda F: -sp.diff(F, t, 2)/a**2 - (Dn - 2)*H/a*sp.diff(F, t) + lapn(F)/a**2
    yy = a*ap*H**2*(sum((xi - yi)**2 for xi, yi in zip(xs, ys)) - (t - tp)**2)
    vals = {t: -sp.Rational(3, 7), tp: -sp.Rational(5, 11), H: sp.Rational(3, 2)}
    vals.update({xi: sp.Rational(k + 1, 3*k + 4) for k, xi in enumerate(xs)})
    vals.update({yi: -sp.Rational(k + 1, 5*k + 4) for k, yi in enumerate(ys)})
    for prof in (sp.exp(Y/3) + Y**3, Y**sp.Rational(-7, 3)):
        lhs = boxn(prof.subs(Y, yy))
        rhs = (H**2*((4*Y - Y**2)*sp.diff(prof, Y, 2) + Dn*(2 - Y)*sp.diff(prof, Y))).subs(Y, yy)
        print(f'  D={Dn}: Box f(y) = H^2[(4y-y^2)f\'\' + D(2-y)f\'] for f = {prof} at a random point:',
              sp.simplify((lhs - rhs).subs(vals)) == 0)

print('== (C) (140), (141) pointwise ==')
Yp = sp.Symbol('Y', positive=True)
L = lambda F: sp.expand((4*Yp - Yp**2)*sp.diff(F, Yp, 2) + D*(2 - Yp)*sp.diff(F, Yp))   # Box/H^2 pointwise
Z = lambda q: (4/Yp)**q
e140 = Z(D - 1) - (2/(D - 2)**2*L(Z(D - 2)) - 2/(D - 2)*Z(D - 2))
e141 = Z(D - 2) - (2/((D - 4)*(D - 3))*L(Z(D - 3)) - 4/(D - 4)*Z(D - 3))
print('  (140):', sp.simplify(sp.powsimp(sp.expand(e140), force=True)) == 0)
print('  (141):', sp.simplify(sp.powsimp(sp.expand(e141), force=True)) == 0)
print('  (142) pointwise: Box/H^2 (4/y)^{D/2-1} = D/2(D/2-1)(4/y)^{D/2-1}:',
      sp.simplify(sp.powsimp(L(Z(D/2 - 1)) - D/2*(D/2 - 1)*Z(D/2 - 1), force=True)) == 0)

print('== (D) delta coefficients ==')
res = sp.simplify(sp.powsimp(Yp**(D/2 - 2)*Z(D/2 - 1)*Yp, force=True))       # y * y^{D/2-2} f : constant = residue
c142 = res*4*sp.pi**(D/2)*H**(2 - D)/sp.gamma(D/2 - 1)/H**2                  # coefficient of i delta/a^D in Box/H^2 f
print('  residue of y^{D/2-2}(4/y)^{D/2-1}:', res, ';  (142) coefficient == (4pi)^{D/2} H^-D/Gamma(D/2-1):',
      sp.simplify(sp.gammasimp(c142 - (4*sp.pi)**(D/2)*H**(-D)/sp.gamma(D/2 - 1))) == 0)
c144 = 2/((D - 4)*(D - 3))*c142
print('  (143)->(144): 2/((D-4)(D-3)) x (142) == i H^-D (4pi)^{D/2}(D-2)/((D-4)(D-3)Gamma(D/2)):',
      sp.simplify(sp.gammasimp(c144 - H**(-D)*(4*sp.pi)**(D/2)*(D - 2)/((D - 4)*(D - 3)*sp.gamma(D/2)))) == 0)
K = sp.I*H**(-D)*sp.pi**(D/2)/((D - 4)*(D - 3)*sp.gamma(D/2)*4**(D/2))
c145 = 4**(2 - D)*sp.I*c144
print('  (145): 4^{2-D} x (144) == K 16(D-2):', sp.simplify(sp.gammasimp(c145 - K*16*(D - 2))) == 0)
B_, one = sp.symbols('B_ one')    # formal: Box/H^2 acting on delta/a^D, and delta/a^D
loc146 = sp.Rational(1, 4)*(2/(D - 2)**2*B_ - 2/(D - 2)*one)*16*(D - 2)
print('  (146) local part: (1/4)[2/(D-2)^2 Box/H^2 - 2/(D-2)] x 16(D-2) =', sp.expand(loc146),
      ' == 8/(D-2) Box/H^2 - 8:', sp.simplify(loc146 - (8/(D - 2)*B_ - 8*one)) == 0)
N = H**(2*D - 4)*sp.pi**(-D)*sp.gamma(D/2 - 1)**2
U = sp.I*H**(D - 4)*sp.gamma(D/2)/((4*sp.pi)**(D/2)*(D - 4)*(D - 3))
print('  N K / U == 4/(D-2)^2:', sp.simplify(sp.gammasimp(N*K/U - 4/(D - 2)**2)) == 0)
