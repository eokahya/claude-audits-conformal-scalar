"""
check_inputs.py -- validation of the printed inputs used by T07 (Paper A,
arXiv:1409.7753v2): (A.74), (A.79) and the de Sitter form of (A.62) on f(y).

Method
    Explicit conformal coordinates, D = 4 (spatial index range 1..3), x' = (eta', 0),
    H = 13/10, F = y^p, A = y^q with p = -37/100, q = -113/100; pure-power integrals.
    (A.74) is tested for every index assignment needed in T07:
      (rho sig alp bet) = (0,0,j',j') summed over j, (j,j,0',0') summed, (0,j,0',j') summed,
    and additionally for two unsummed sets (0,1,0',2'), (1,2,1',3').  (A.79) and
    Box f(y) = H^2[(4y - y^2) f'' + D(2-y) f'] are tested directly.
    Three random spacelike points (seed 11), 40-digit precision.
Expected result  all relative residuals < 1e-30.
Runtime  about 30 s.
"""
import random
import sympy as sp
import mpmath as mp

mp.mp.dps = 40
R = sp.Rational
H = R(13, 10)
pv, qv = R(-37, 100), R(-113, 100)
Dv = 4
t, tp = sp.symbols('t tp')
xs = sp.symbols('x1:%d' % Dv)
X = [t] + list(xs)                       # unprimed coordinates
xps = sp.symbols('z1:%d' % Dv)           # primed spatial coordinates
Xp = [tp] + list(xps)
a, ap = -1/(H*t), -1/(H*tp)
r2 = sum((xs[i] - xps[i])**2 for i in range(Dv - 1))
yy = a*ap*H**2*(r2 - (t - tp)**2)
Ys = sp.Symbol('Y', positive=True)


def Ipow(expr, n=1):
    """pure-power n-fold integral of a sum of powers of Ys"""
    for _ in range(n):
        expr = sp.expand(expr)
        out = 0
        for term in sp.Add.make_args(expr):
            c, e = sp.powsimp(term, force=True).as_coeff_exponent(Ys)
            out += c*Ys**(e + 1)/(e + 1)
        expr = out
    return expr


Fy, Ay = Ys**pv, Ys**qv
dF = sp.diff(Fy, Ys)
dA = [sp.diff(Ay, Ys, k) for k in range(5)]
sub = lambda e: e.subs(Ys, yy)
G = sub(Ipow(Fy*dA[4], 4))
J1 = sub(Ipow(dF*dA[1]) + Ipow(dF*dA[2], 2) + Ipow(dF*dA[3], 3))
K2 = sub(Ipow(dF*dA[2]) + Ipow(dF*dA[3], 2))
K3 = sub(Ipow(dF*dA[3]))
Fe, Ae = yy**pv, yy**qv


def Dy(*idx):
    e = yy
    for v in idx:
        e = sp.diff(e, v)
    return e


def eq74(r, s, al, be):
    lhs = Fe*sp.diff(Ae, r, s, al, be)
    y_ = Dy
    sym2 = lambda P, Q: sp.Rational(1, 2)*(P + Q)
    c2 = (2*sym2(y_(r)*y_(s, al, be), y_(s)*y_(r, al, be)) + 2*sym2(y_(al)*y_(be, r, s), y_(be)*y_(al, r, s))
          + y_(r, s)*y_(al, be) + 2*sym2(y_(r, al)*y_(be, s), y_(r, be)*y_(al, s)))
    four = sp.Rational(1, 4)*(y_(r)*y_(s, al)*y_(be) + y_(r)*y_(s, be)*y_(al) + y_(s)*y_(r, al)*y_(be) + y_(s)*y_(r, be)*y_(al))
    c3 = 4*four + y_(r)*y_(s)*y_(al, be) + y_(al)*y_(be)*y_(r, s)
    rhs = sp.diff(G, r, s, al, be) + y_(r, s, al, be)*J1 + c2*K2 + c3*K3
    return lhs, rhs


random.seed(11)
pts = []
while len(pts) < 3:
    pt = {t: -R(random.randint(20, 90), 37), tp: -R(random.randint(20, 90), 41)}
    for v in xs + xps:
        pt[v] = R(random.randint(-60, 60), 23)
    if sum((pt[xs[i]] - pt[xps[i]])**2 for i in range(Dv - 1)) > (pt[t] - pt[tp])**2*R(11, 10):
        pts.append(pt)


def check(label, lhs, rhs):
    vars_ = X + Xp
    fl = sp.lambdify(vars_, lhs, 'mpmath')
    fr = sp.lambdify(vars_, lhs - rhs, 'mpmath')
    rel = []
    for pt in pts:
        args = [mp.mpf(pt[v].p)/pt[v].q for v in vars_]
        rel.append(mp.nstr(abs(fr(*args))/abs(fl(*args)), 4))
    print('%-50s %s' % (label, ', '.join(rel)))


# (A.74), summed index sets used in T07
L = Rr = 0
for j in range(1, Dv):
    l_, r_ = eq74(t, t, Xp[j], Xp[j]); L += l_; Rr += r_
check('(A.74) (0,0,j\',j\') summed', L, Rr)
L = Rr = 0
for j in range(1, Dv):
    l_, r_ = eq74(X[j], X[j], tp, tp); L += l_; Rr += r_
check('(A.74) (j,j,0\',0\') summed', L, Rr)
L = Rr = 0
for j in range(1, Dv):
    l_, r_ = eq74(t, X[j], tp, Xp[j]); L += l_; Rr += r_
check('(A.74) (0,j,0\',j\') summed', L, Rr)
check('(A.74) (0,1,0\',2\')', *eq74(t, X[1], tp, Xp[2]))
check('(A.74) (1,2,1\',3\')', *eq74(X[1], X[2], Xp[1], Xp[3]))
# (A.79)
f = Fy*dA[3]
lap = lambda e: sum(sp.diff(e, v, 2) for v in xs)
u = a*ap*H**2*r2
check('(A.79)  u f = -(D-1)/2 I[f] + lap I^2[f]/(4 a a\' H^2)', u*sub(f),
      -R(Dv - 1, 2)*sub(Ipow(f)) + lap(sub(Ipow(f, 2)))/(4*a*ap*H**2))
# Box on f(y), from (A.62)
box = lambda e: -sp.diff(e, t, 2)/a**2 - (Dv - 2)*H*sp.diff(e, t)/a + lap(e)/a**2
g = Ys**pv
check('Box f(y) = H^2[(4y-y^2) f\'\' + D(2-y) f\']', box(sub(g)),
      H**2*sub((4*Ys - Ys**2)*sp.diff(g, Ys, 2) + Dv*(2 - Ys)*sp.diff(g, Ys)))
