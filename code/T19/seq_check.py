"""seq_check.py -- sequential-pass checks of T19 with the corrected inputs (ledger T18-1).

Purpose
    Independent checks of the corrected T19 results, written separately from derived.py:
    (a) prefactor algebra: (B.104) carries kappa kappa~ = (D-2) kappa^2/(8(D-1)) (ledger T18-1),
        so the local log term  -8i(D-1)/(D-3) kappa kappa~ k H^2 a^2 delta^D  equals
        -i kappa^2 k H^2 (D-2)/(D-3) a^2 delta^D, i.e. d3 = -(D-2)/(D-3) in T10 units (k/H^2);
        compared with T18's hidden-delta prediction for terms 5+6 (log share).
    (b) delta normalization of d_0^2 i Delta_cf, analytically: in a spatial Fourier mode q the
        Feynman propagator 1/(4 pi^2 (r^2 - (|t| - i eps)^2)) is e^{-iq|t|}/(2q); the jump of its
        t-derivative at t = 0 gives d_t^2 G~ = -q^2 G~ - i delta(t), i.e. d_0^2 G = Lap G - i delta^4.
    (c) brute-force pointwise check at D = 4 (two spacelike points, 30 digits) of the full log part
        of terms 2, 5, 6 of (B.104), with prefactor kappa kappa~ (kappa = 1, kappa~ = 1/12), against
        the corrected Table II in units kappa^2 H^4/(4pi)^4: single row (aa')(a^2+a'^2) H^2 Lap : 4/(3x).
Method   sympy (exact algebra; explicit-coordinate differentiation for (c)).
Expected (a) True, True; (b) delta coefficient -i; (c) relative differences < 1e-25.
Runtime  ~3 s.
"""
import sympy as sp

D = sp.Symbol('D')

# ---------------- (a) prefactor algebra ----------------
C1, C4 = sp.Integer(4), 4 * (D - 1) / (D - 3)                 # (B.105)
w = (D - 2) / (8 * (D - 1))                                   # kappa kappa~ / kappa^2  (T18-1)
loc_kk = -2 * C4                                              # local coefficient, units i kappa kappa~ k H^2 a^2 delta
loc_k2 = sp.factor(sp.simplify(w * loc_kk))
nl_kk = sp.factor(C4 - C1)
print('(a) nonlocal coef [kappa kappa~ k H^2 (aa\')^(D/2-1)(a^2+a\'^2) Lap F]:', nl_kk)
print('    local coef [i kappa kappa~ k H^2 a^2 delta^D]:', sp.factor(loc_kk))
print('    local coef [i kappa^2 k H^2 a^2 delta^D] = d3 (T10 units k/H^2):', loc_k2, ' D=4:', loc_k2.subs(D, 4))
X_T18 = 8 * (D - 1) / (D - 3)       # T18 corrected output (6): -iM~^2 > -i kappa kappa~ X delta, X/P = 8(D-1)/(D-3)
print('    agrees with T18 X/P = 8(D-1)/(D-3):', sp.simplify(-loc_kk - X_T18) == 0,
      '  with T18 d3 = -(D-2)/(D-3):', sp.simplify(loc_k2 + (D - 2) / (D - 3)) == 0)
print('    D=4, units i kappa^2/(4pi)^2 (k = 2 H^2/(16 pi^2)): H^4 a^2 delta^4 coefficient', 2 * loc_k2.subs(D, 4))
print('    nonlocal near D=4: no pole; kappa kappa~ -> kappa^2/12, nonlocal coef 8 -> 2/3 kappa^2 k H^2 (aa\')(a^2+a\'^2) Lap F')

# ---------------- (b) delta normalization ----------------
t, q = sp.symbols('t q', real=True)
q = sp.Symbol('q', positive=True)
Gp = sp.exp(-sp.I * q * t) / (2 * q)        # t > 0
Gm = sp.exp(sp.I * q * t) / (2 * q)         # t < 0
jump = sp.simplify((sp.diff(Gp, t) - sp.diff(Gm, t)).subs(t, 0))
regular_ok = sp.simplify(sp.diff(Gp, t, 2) + q**2 * Gp) == 0 and sp.simplify(sp.diff(Gm, t, 2) + q**2 * Gm) == 0
print('(b) G~(t) = e^{-iq|t|}/(2q): regular part d_t^2 G~ = -q^2 G~:', regular_ok,
      ';  delta coefficient (jump of d_t G~):', jump)
# Fourier transform used: int d^3x e^{-iq.x}/(r^2+m^2) = 2 pi^2 e^{-q m}/q with m = sqrt(-t^2 + i eps) -> i|t|
r, m = sp.symbols('r m', positive=True)
ft = sp.simplify(4 * sp.pi / q * sp.integrate(r * sp.sin(q * r) / (r**2 + m**2), (r, 0, sp.oo)))
print('    int d^3x e^{-iq.x}/(r^2+m^2) =', ft, '; times 1/(4 pi^2) with m -> i|t|: e^{-iq|t|}/(2q)')

# ---------------- (c) pointwise brute force at D = 4 ----------------
H = sp.Rational(7, 10)
eta, etap = sp.symbols('eta etap', negative=True)
xs = sp.symbols('x1:4', real=True)
a, ap = -1 / (H * eta), -1 / (H * etap)
y = a * ap * H**2 * (sum(xi**2 for xi in xs) - (eta - etap)**2)
F = H**2 / (4 * sp.pi**2 * y)                     # (B.58) at D = 4
G = a * ap * F
k = H**2 / (8 * sp.pi**2)
L = sp.log(a) + sp.log(ap)
kap, kapt = 1, sp.Rational(1, 12)                 # kappa kappa~ = 1/12 at D = 4
C4n = C4.subs(D, 4)
d0 = lambda f: sp.diff(f, eta)
d0p = lambda f: sp.diff(f, etap)
T2 = -C1 * sum(sp.diff(sp.diff(G, xi) * (d0(d0(k * L)) + d0p(d0p(k * L))), xi) for xi in xs)
T5 = C4n * d0(d0(G) * d0p(d0p(k * L)))
T6 = C4n * d0p(d0p(G) * d0(d0(k * L)))
brute = kap * kapt * (T2 + T5 + T6)
# corrected Table II, unit kappa^2 H^4/(4pi)^4, row (aa')(a^2+a'^2) H^2 Lap with f(x) = 4/(3x), x = y/4
xsym = sp.Symbol('xx', positive=True)
f = (sp.Rational(4, 3) / xsym)
U = H**4 / (4 * sp.pi)**4
lapf = sum(sp.diff(f.subs(xsym, y / 4), xi, 2) for xi in xs)
table = U * a * ap * (a**2 + ap**2) * H**2 * lapf
PTS = [dict(eta=sp.Rational(-13, 10), etap=sp.Rational(-7, 10), x=(sp.Rational(9, 10), sp.Rational(-1, 2), sp.Rational(7, 5))),
       dict(eta=sp.Rational(-21, 10), etap=sp.Rational(-3, 2), x=(sp.Rational(2, 1), sp.Rational(3, 10), sp.Rational(-4, 5)))]
for i, pt in enumerate(PTS):
    sub = {eta: pt['eta'], etap: pt['etap'], **{xi: pt['x'][j] for j, xi in enumerate(xs)}}
    b = sp.N(brute.subs(sub), 30)
    tv = sp.N(table.subs(sub), 30)
    print(f'(c) point {i}: brute (kappa kappa~ prefactor) = {b}   corrected Table II [kappa^2] = {tv}   rel diff = '
          f'{float(abs(b - tv) / abs(b)):.1e}')
