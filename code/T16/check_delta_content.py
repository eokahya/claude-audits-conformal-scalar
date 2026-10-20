"""check_delta_content.py -- delta-function content of the kinetic normal parts and of their row representation (T16).

Purpose   T14 handed over (its corrected output (7)): the normal parts (76)-(82) contain delta terms from
          the constant coincident values of the propagators, and the rows must produce them.  The pointwise
          tests of check_canonical.py / check_pointwise.py are blind to delta terms at x = x'.  This script
          fixes the delta content for the constant parts A_c, B_c, C_c of A(y), B(y), C(y) (the only parts
          that can produce delta terms in dimensional regularization: y^s delta = 0 for every non-integer
          power s, and y^n delta = 0 for n >= 1 since no derivative acts on the inner delta).
Equations checked
          (a) the kernel identity used for alpha:  a^{D/2+1} (Box + m H^2) (a^{1-D/2} g) = d^2 g + 2 m H^2 a^2 g,
              m = D(D-2)/4 (from B (55)), symbolically, g = g(eta, x) arbitrary;
          (b) the derived rows (derived.py) for constant propagators reduce to
                term-2 unit : alpha F + gamma1 [m^2 F - 2m Bop F] - delta F + m eps2 F + zeta F   (identity (Q)),
                terms 1,3,4 : delta F - m eps2 F - 3 zeta F,
                terms 5-8   : B_c{-2 eps3[(D-1)yF'+y^2F''] - (3/2) delta F - 2 eps2[yF'] - (1/2) eps2[Bop F]
                               - 4 n0^2 eps1 F + 4 zeta F};
          (c) the local (delta) content of these rows under reading R ("f_X are functions of y, computed
              pointwise, so Bop F = m F inside an f_X; the external operators act as distributions"),
              compared with the exact delta content of the normal parts.
Method    (a) sympy with a = -1/(H eta).  (b) powcalc with A = B = C = 1.  (c) every operator containing Box
          (alpha, beta1, beta2, delta) acting on c * F produces delta terms through
          Box F = m H^2 F + i delta^D / a^D (the CC propagator equation, F of (58) as physical-frame F(y));
          as kernels acting on a test function g(x'):
              alpha -> -d0^2 + Lap + 2 m H^2 a^2,  beta1 -> H^2 a^2,  beta2 -> 2 H^2 a^2,  delta -> 2 Lap
          (times i c); eps, gamma, zeta produce none (Lap^k Phi are the distributional derivatives of
          Phi = (aa')^{D/2-1} F, which carries no extra delta under the B (60) convention).
          Exact normal-part content (by hand, notes): with d^2 Phi = i delta, d0 d'0 Phi = i delta - Lap Phi:
              term-2 unit normal:  -i Lap delta;  inner delta (B (64)):  + i d0 d'0 delta  -> -d0^2;
              terms 1+3+4 (with their -1): +2 i Lap delta;   terms 5-8: -3 i Lap delta (normal), term-8 inner -i Lap delta.
Expected  (a) True.  (b) True for all three groups.  (c) terms 1,3,4 and terms 5-8: rows reproduce the normal
          part exactly; term-2 unit: rows = normal + inner + 2 m H^2 a^2 (times i A_c delta).
          (d) resumed sequential pass: (d1) with beta1 F kept as a distribution (kernel H^2 a^2) instead of
              gamma1[Bop F] = m gamma1 F, the term-2 rows give normal + inner exactly (origin of 2 m H^2 a^2);
              (d2) the totals over all nine terms agree with the completed T14 corrected output (7).
Runtime   ~ 5 s.
"""
import sympy as sp
from powcalc import PS, Y, d, I
from opmaps import Bop, add
import derived as dv

D = sp.Symbol('D')
n0 = D / 2 - 1
m = D * (D - 2) / 4

# ------------------------------------------------------------- (a) kernel identity for alpha
eta, H = sp.symbols('eta H', negative=False)
x = sp.Symbol('x')
g = sp.Function('g')(eta, x)
a = -1 / (H * eta)


def Box(f):
    # B (55) with a single spatial direction standing for Lap (Lap commutes with functions of eta)
    return -sp.diff(f, eta, 2) / a**2 - (D - 2) * H / a * sp.diff(f, eta) + sp.diff(f, x, 2) / a**2


lhs = a**(D / 2 + 1) * (Box(a**(1 - D / 2) * g) + m * H**2 * a**(1 - D / 2) * g)
rhs = -sp.diff(g, eta, 2) + sp.diff(g, x, 2) + 2 * m * H**2 * a**2 * g
print('(a) a^{D/2+1}(Box + m H^2)(a^{1-D/2} g) = d^2 g + 2 m H^2 a^2 g :',
      sp.simplify(sp.expand(lhs - rhs)) == 0)

# ------------------------------------------------------------- (b) rows for constant propagators
one = PS.const(1)
F = PS.mono(1 - D / 2)
u = {k: f(one, F) for k, f in dv.UNITS.items() if k in (1, 2, 34, 5, 67, 8)}
term2 = u[2]
t134 = add(u[1], u[34], coeffs=[-1, -1])
t58 = add(u[5], u[67], u[8], coeffs=[1, 1, 1])


def same(r1, r2):
    ks = set(r1) | set(r2)
    return all((r1.get(k, PS()) - r2.get(k, PS())).is_zero() for k in ks)


E = lambda f: d(f) * ((D - 1) * Y) + d(f, 2) * Y**2
exp2 = {'alpha': F, 'gamma1': F * m**2 + Bop(F) * (-2 * m), 'delta': -F, 'eps2': F * m, 'zeta': F}
exp134 = {'delta': F, 'eps2': F * (-m), 'zeta': F * (-3)}
exp58 = {'eps3': E(F) * (-2), 'delta': F * sp.Rational(-3, 2), 'eps2': d(F) * Y * (-2) + Bop(F) * sp.Rational(-1, 2),
         'eps1': F * (-4 * n0**2), 'zeta': F * 4}
print('(b) term-2 unit rows (A = 1) reduce to identity (Q) with G = F :', same(term2, exp2))
print('(b) terms 1+3+4 rows (A = 1) = delta F - m eps2 F - 3 zeta F     :', same(t134, exp134))
print('(b) terms 5-8 rows (B = 1) = stated combination                 :', same(t58, exp58))

# ------------------------------------------------------------- (c) local content under reading R
Fexp = sp.expand(1 - D / 2)
KER = {'alpha': {'d0^2': -1, 'Lap': 1, 'H2a2': 2 * m}, 'beta1': {'H2a2': 1}, 'beta2': {'H2a2': 2},
       'delta': {'Lap': 2}}


def local_R(rows):
    out = {'d0^2': 0, 'Lap': 0, 'H2a2': 0}
    for op, f in rows.items():
        if op not in KER:
            continue
        c = sum((cv for s, cv in f.d.items() if sp.simplify(sp.expand(s) - Fexp) == 0), 0)
        for k, v in KER[op].items():
            out[k] = sp.factor(sp.simplify(out[k] + c * v))
    return out


true = {
    'term-2 unit (normal)': {'d0^2': 0, 'Lap': -1, 'H2a2': 0},
    'term-2 unit (normal + inner)': {'d0^2': -1, 'Lap': -1, 'H2a2': 0},
    'terms 1+3+4 (normal; no inner delta)': {'d0^2': 0, 'Lap': 2, 'H2a2': 0},
    'terms 5-8 (normal)': {'d0^2': 0, 'Lap': -3, 'H2a2': 0},
    'terms 5-8 (normal + inner of term 8)': {'d0^2': 0, 'Lap': -4, 'H2a2': 0},
}
for name, rows in [('term-2 unit', term2), ('terms 1+3+4', t134), ('terms 5-8', t58)]:
    print(f'(c) reading R, {name:12s}: local content (units i x const x delta, acting on g) =', local_R(rows))
for k, v in true.items():
    print(f'    exact: {k:38s}', v)
r2 = local_R(term2)
print('(c) term-2 unit: rows_R - (normal + inner) =',
      {k: sp.simplify(r2[k] - true['term-2 unit (normal + inner)'][k]) for k in r2}, ' (expected H2a2: 2m = D(D-2)/2)')

# ------------------------------------------------------------- (d) resumed sequential pass: cross-checks
# (d1) If beta1 F is kept as a distribution (kernel H^2 a^2) instead of being converted pointwise to
#      gamma1[Bop F] = m gamma1 F, identity (Q) for the term-2 unit reproduces normal + inner exactly:
rows_beta1 = {'alpha': 1, 'beta1': -2 * m, 'delta': -1}       # coefficients of c * F with delta content
loc_b1 = {'d0^2': 0, 'Lap': 0, 'H2a2': 0}
for op, c in rows_beta1.items():
    for k, v in KER[op].items():
        loc_b1[k] = sp.simplify(loc_b1[k] + c * v)
print('(d1) term-2 unit with beta1 kept distributional:', loc_b1,
      ' equals normal + inner:', all(sp.simplify(loc_b1[k] - true['term-2 unit (normal + inner)'][k]) == 0 for k in loc_b1))
# (d2) Totals with the coefficients of (62) and the constants A_c = -k Pc, B_c = -k/(D-2), C_c = k/((D-2)(D-3)),
#      compared with T14 corrected output (7) (resumed T14), units i kappa^2 k:
Pc = sp.Symbol('Pc')
CA, CC = (D - 1) / (D - 3), 2 * (D - 2) / (D - 3)
Ac, Bc, Cc = -Pc, -1 / (D - 2), 1 / ((D - 2) * (D - 3))
lap_normal = CA * Ac * (-1) + (-CC) * Cc * (-1) + Ac * 2 + Bc * (-3)
d0_inner = CA * Ac * (-1) + (-CC) * Cc * (-1)       # inner delta of terms 2, 9: (unit const) x (-d0^2)
lap_total = lap_normal + Bc * (-1)                    # inner delta of term 8: B_c x (-Lap)
T14_hidden = (CA - 2) * Pc + 2 / (D - 3)**2 + 3 / (D - 2)
X = CA * Pc + 2 / (D - 3)**2
T14_full_lap = X + 4 / (D - 2) - 2 * Pc
print('(d2) hidden Lap delta content of the normal parts (all nine terms) = T14 (7):',
      sp.simplify(lap_normal - T14_hidden) == 0)
print('(d2) normal + inner: d0^2 coefficient = +X (T14 (7)):', sp.simplify(d0_inner - X) == 0,
      '; Lap coefficient = X + 4/(D-2) - 2Pc (T14 (7)):', sp.simplify(lap_total - T14_full_lap) == 0)
