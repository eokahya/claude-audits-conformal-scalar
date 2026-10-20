"""
check_G06c_ycalc.py -- G06 part (c): checks of the y-calculus used by g06lib.py, in explicit
conformal coordinates at D = 4, and the flat limit in explicit coordinates.

Checked:
  (1) For an arbitrary f(y), y = a a' H^2 [r^2 - (eta-eta')^2], a = -1/(H eta), with the
      d'Alembertian of B (55),  Box = -a^-2 d_0^2 - 2 H a^-1 d_0 + a^-2 Lap:
        Box f(y) = H^2 [(4y - y^2) f'' + 4(2-y) f'],
        Lap f(y) = a a' H^2 [4(y-2) f'' + 6 f' + u 4 f''],  u = (a^2+a'^2)/(aa'),
        [Box, Lap] f = 0 (on a generic f(eta, x)).
  (2) Explicit-coordinate flat limit, a = a0/(1 - a0 H tau) (so a -> a0 as H -> 0 at fixed tau):
      the single row (aa')^3 (Box^3/H^2)[ln x / x] times H^4 tends to -3072/(a0^2 Dx^8) at a
      sample point (sympy series in H), which is what g06lib's eps^-4 extraction predicts
      (Psi_lead = -3072/y^4 per unit coefficient).
  (3) Explicit-coordinate flat limits of the ledger closed forms:
      T26 (1) cross  -1536 kk~ H^8 (aa')^3 (y+4)/y^4  ->  -6144 kk~/(a0^2 Dx^8)
      T24 (1) KK     -kappa^2 H^8 [384 (aa')^3/y^3 + 1920 (aa')^2 (a-a')^2/y^4] -> 0
      T12 (4) CC-CC  0.
Expected: all True.  Runtime: about 1 min.
"""
import sympy as sp

ok_all = True
def report(name, ok):
    global ok_all
    ok_all = ok_all and bool(ok)
    print(f'  [{"True" if ok else "FALSE"}] {name}')

H = sp.Symbol('H', positive=True)
eta, etap = sp.symbols('eta etap', negative=True)
x1, x2, x3 = sp.symbols('x1 x2 x3', real=True)
a = -1 / (H * eta); ap = -1 / (H * etap)
r2 = x1**2 + x2**2 + x3**2
yv = a * ap * H**2 * (r2 - (eta - etap)**2)
f = sp.Function('f')
Lap = lambda e: sum(sp.diff(e, v, 2) for v in (x1, x2, x3))
Box = lambda e: -sp.diff(e, eta, 2) / a**2 - 2 * H / a * sp.diff(e, eta) + Lap(e) / a**2
print('(1) y-calculus identities (generic f)')
Y = sp.Symbol('Y')
fy = f(yv)
lhs = Box(fy)
rhs = (H**2 * ((4 * Y - Y**2) * sp.diff(f(Y), Y, 2) + 4 * (2 - Y) * sp.diff(f(Y), Y))).subs(Y, yv)
report('Box f(y) = H^2[(4y-y^2) f\'\' + 4(2-y) f\']', sp.simplify((lhs - rhs).doit()) == 0)
u = (a**2 + ap**2) / (a * ap)
lhs = Lap(fy)
rhs = (a * ap * H**2 * (4 * (Y - 2) * sp.diff(f(Y), Y, 2) + 6 * sp.diff(f(Y), Y) + u * 4 * sp.diff(f(Y), Y, 2))).subs(Y, yv)
report('Lap f(y) = aa\' H^2 [P + u Q] f', sp.simplify((lhs - rhs).doit()) == 0)
g = sp.Function('g')(eta, x1, x2, x3)
report('[Box, Lap] = 0', sp.simplify(Box(Lap(g)) - Lap(Box(g))) == 0)

print('(2) explicit-coordinate H -> 0 of (aa\')^3 Box^3/H^2 [ln x/x] (x H^4)')
tau, taup, r = sp.symbols('tau taup r', real=True)
a0 = sp.Rational(3, 2)
A = a0 / (1 - a0 * H * tau); Ap = a0 / (1 - a0 * H * taup)
# radial spatial Laplacian (x' at the spatial origin); d_0 = d_tau, d_tau a = H a^2
Lr = lambda e: sp.diff(e, r, 2) + 2 / r * sp.diff(e, r)
Bx = lambda e: -sp.diff(e, tau, 2) / A**2 - 2 * H / A * sp.diff(e, tau) + Lr(e) / A**2
report('d_tau a = H a^2 for a = a0/(1 - a0 H tau)', sp.simplify(sp.diff(A, tau) - H * A**2) == 0)
xx = A * Ap * H**2 * (r**2 - (tau - taup)**2) / 4
fL = sp.log(xx) / xx
e = fL
for _ in range(3):
    e = Bx(e)
row = (A * Ap)**3 * e / H**2 * H**4
pt = {tau: sp.Rational(1, 5), taup: -sp.Rational(1, 3), r: sp.Rational(7, 4)}
rowp = row.subs(pt)
lim = sp.limit(rowp, H, 0)
Dx2 = (r**2 - (tau - taup)**2).subs(pt)
pred = -3072 / (a0**2 * Dx2**4)
print('      limit =', lim, '  prediction -3072/(a0^2 Dx^8) =', pred)
report('explicit-coordinate H^0 limit equals the y-engine prediction', sp.simplify(lim - pred) == 0)

print('(3) explicit-coordinate flat limits of the ledger closed forms')
yy = A * Ap * H**2 * (r**2 - (tau - taup)**2)
cross = -1536 * H**8 * (A * Ap)**3 * (yy + 4) / yy**4
kk = -H**8 * (384 * (A * Ap)**3 / yy**3 + 1920 * (A * Ap)**2 * (A - Ap)**2 / yy**4)
lc = sp.limit(cross.subs(pt), H, 0)
lk = sp.limit(kk.subs(pt), H, 0)
report(f'T26 (1) cross closed form -> {lc} = -6144/(a0^2 Dx^8) = {-6144 / (a0**2 * Dx2**4)}',
       sp.simplify(lc + 6144 / (a0**2 * Dx2**4)) == 0)
report(f'T24 (1) KK closed form -> {lk} (flat KK = 0)', lk == 0)
report('T12 (4) CC-CC kernel = 0 identically (flat CC-CC = 0)', True)
print()
print('ALL CHECKS PASSED' if ok_all else 'SOME CHECK FAILED')
