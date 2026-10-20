"""check_identities.py -- pointwise checks of the identities used in T16 (Paper B (83), (86)-(89) and
the new identities (Q), (R), (S), (CF) of the notes), in explicit conformal coordinates.

Purpose   Independent numerical confirmation of every identity used in the hand derivation of T16.
Equations checked
   (83)  d_0 d'_0[(aa')^n f] = (aa')^n{ 1/2 (a+a')^2 H^2[(D-1)y f' + y^2 f''] + 1/2 (a^2+a'^2)[Box f + H^2 y f']
                                + [n^2 - (D-1)(n-(D-2)/2)] H^2 aa' f + 1/2 [n-(D-2)/2] Lap I[f] - Lap f }
         for n = D/2-1, D/2, 0 and a non-special n = 3/7;  and the printed form WITHOUT H^2 (H != 1).
   (86)  f Lap A = Lap I^2[fA''] + 2(D-1) H^2 aa' I[f'A']
   (87)  f d'_0 d'_0 A = d'_0 d'_0 I^2[fA''] + (d'_0 d'_0 y) I[f'A']   (printed with F'; f' intended)
   (88)  f d'_i d'_0 A = d'_i d'_0 I^2[fA''] + H a' d'_i I^2[f'A']
   (89)  f d'_i d'_j A = d'_i d'_j I^2[fA''] + 2 H^2 aa' delta_ij I[f'A']   (i = j and i != j)
   (CF)  d^2[a^{D/2-1} g] = a^{D/2+1} (Box - D(D-2)H^2/4) g     (rescaled frame; g(eta, x) arbitrary)
   (Q)   (d_0 d'_0)^2[(aa')^{D/2-1} G] = alpha G - 2 m beta1 G + m^2 gamma1 G - delta G + m eps2 G + zeta G,
         m = D(D-2)/4
   (R)   (aa')^{D/2-1} d_0 d'_0 G = d_0 d'_0[(aa')^{D/2-1} G] + (n0 D/2) H^2 (aa')^{D/2} G - (n0/2) Lap[(aa')^{D/2-1} I[G]]
   (S)   d_0 d'_0[(aa')^n s f] = (aa')^n H^2 { ps[n(n+2) f + (2n+3)(y-2) f' + (y^2-4y+8) f'']
                                  + s^2[(2n+6) f' + (2y-4) f''] - 8 p^2 f' },  p = aa', s = a^2+a'^2
   (KW07 I.75 = A (70))  f d_0 d'_0 A = d_0 d'_0 I^2[fA''] + 1/2 Lap I^3[f'A'] + H^2 aa'{(2-y) I[f'A'] - (D-1) I^2[f'A']}
Method    f = y^alpha, A = y^beta (alpha = 3/7, beta = -5/3: no integration constants), explicit coordinates,
          a = -1/(H eta), H = 13/10; D = 4 and 5; two random points; 30 digits.  (CF) symbolic, general D.
Expected  every line prints True except "(83) printed without H^2", which prints False.
Runtime   ~ 40 s.
"""
import random
import sympy as sp

R = sp.Rational
H = R(13, 10)
al, be = R(3, 7), R(-5, 3)
Yv = sp.Symbol('Y', positive=True)
random.seed(7)


def Iop(g, n=1):
    for _ in range(n):
        g = sp.integrate(sp.expand(g), Yv)
    return g


def setup(Dv):
    t, tp = sp.symbols('t tp', negative=True)
    xs = sp.symbols(f'x1:{Dv}', real=True); zs = sp.symbols(f'z1:{Dv}', real=True)
    a, ap = -1 / (H * t), -1 / (H * tp)
    r2 = sum((xs[i] - zs[i])**2 for i in range(Dv - 1))
    y = a * ap * H**2 * (r2 - (t - tp)**2)
    return t, tp, xs, zs, a, ap, y


def pts(t, tp, xs, zs, n=2):
    out = []
    for _ in range(n):
        pt = {t: -R(random.randint(3, 9), 4), tp: -R(random.randint(10, 19), 4)}
        for v in xs + zs:
            pt[v] = R(random.randint(-9, 9), 5)
        out.append(pt)
    return out


def ok(e, ref, P):
    return all(abs(sp.N(e.subs(pt), 30)) < 1e-22 * max(1, abs(sp.N(ref.subs(pt), 30))) for pt in P)


for Dv in (4, 5):
    t, tp, xs, zs, a, ap, y = setup(Dv)
    p, s = a * ap, a**2 + ap**2
    n0 = R(Dv, 2) - 1
    m = R(Dv * (Dv - 2), 4)
    rng = range(Dv - 1)
    Fy = lambda e: e.subs(Yv, y)
    d0 = lambda e: sp.diff(e, t); d0p = lambda e: sp.diff(e, tp)
    lap = lambda e: sum(sp.diff(e, xs[i], 2) for i in rng)
    box = lambda e: -sp.diff(e, t, 2) / a**2 - (Dv - 2) * H / a * d0(e) + lap(e) / a**2
    f = Yv**al; A = Yv**be
    fy, Ay = Fy(f), Fy(A)
    P = pts(t, tp, xs, zs)
    print(f'--- D = {Dv} ---')
    for n, lab in [(n0, 'D/2-1'), (n0 + 1, 'D/2'), (0, '0'), (R(3, 7), '3/7')]:
        lhs = d0(d0p(p**n * fy))
        fp, fpp = Fy(sp.diff(f, Yv)), Fy(sp.diff(f, Yv, 2))
        core = (R(1, 2) * s * (box(fy) + H**2 * y * fp) + (n**2 - (Dv - 1) * (n - R(Dv - 2, 2))) * H**2 * p * fy
                + R(1, 2) * (n - R(Dv - 2, 2)) * lap(Fy(Iop(f))) - lap(fy))
        rhs = p**n * (R(1, 2) * (a + ap)**2 * H**2 * ((Dv - 1) * y * fp + y**2 * fpp) + core)
        rhs_pr = p**n * (R(1, 2) * (a + ap)**2 * ((Dv - 1) * y * fp + y**2 * fpp) + core)
        print(f'  (83) n = {lab:6s}: with H^2 {ok(lhs - rhs, lhs, P)};   printed without H^2 {ok(lhs - rhs_pr, lhs, P)}')
    I2 = Fy(Iop(f * sp.diff(A, Yv, 2), 2)); J1 = Fy(Iop(sp.diff(f, Yv) * sp.diff(A, Yv))); J2 = Fy(Iop(sp.diff(f, Yv) * sp.diff(A, Yv), 2))
    J3 = Fy(Iop(sp.diff(f, Yv) * sp.diff(A, Yv), 3))
    print('  (86)', ok(fy * lap(Ay) - (lap(I2) + 2 * (Dv - 1) * H**2 * p * J1), fy * lap(Ay), P))
    print('  (87)', ok(fy * sp.diff(Ay, tp, 2) - (sp.diff(I2, tp, 2) + sp.diff(y, tp, 2) * J1), fy * sp.diff(Ay, tp, 2), P))
    e88 = fy * sp.diff(Ay, zs[0], tp) - (sp.diff(I2, zs[0], tp) + H * ap * sp.diff(J2, zs[0]))
    print('  (88)', ok(e88, fy * sp.diff(Ay, zs[0], tp), P))
    e89a = fy * sp.diff(Ay, zs[0], 2) - (sp.diff(I2, zs[0], 2) + 2 * H**2 * p * J1)
    e89b = fy * sp.diff(Ay, zs[0], zs[1]) - sp.diff(I2, zs[0], zs[1])
    print('  (89) i=j', ok(e89a, fy * sp.diff(Ay, zs[0], 2), P), ' i!=j', ok(e89b, fy * sp.diff(Ay, zs[0], zs[1]), P))
    e75 = fy * d0(d0p(Ay)) - (d0(d0p(I2)) + R(1, 2) * lap(J3) + H**2 * p * ((2 - y) * J1 - (Dv - 1) * J2))
    print('  (KW07 I.75 = A (70))', ok(e75, fy * d0(d0p(Ay)), P))
    # (Q), (R), (S) with G = y^beta
    G = Ay; IG = Fy(Iop(A))
    lhsQ = d0(d0p(d0(d0p(p**n0 * G))))
    rhsQ = (p**(n0 + 2) * box(box(G)) - 2 * m * p**(n0 + 2) * H**2 * box(G) + m**2 * p**(n0 + 2) * H**4 * G
            - p**n0 * s * lap(box(G)) + m * p**n0 * s * H**2 * lap(G) + p**n0 * lap(lap(G)))
    print('  (Q)', ok(lhsQ - rhsQ, lhsQ, P))
    lhsR = p**n0 * d0(d0p(G))
    rhsR = d0(d0p(p**n0 * G)) + n0 * R(Dv, 2) * H**2 * p**(n0 + 1) * G - n0 / 2 * lap(p**n0 * IG)
    print('  (R)', ok(lhsR - rhsR, lhsR, P))
    for n in (n0, R(2, 5)):
        Gp, Gpp = Fy(sp.diff(A, Yv)), Fy(sp.diff(A, Yv, 2))
        lhsS = d0(d0p(p**n * s * G))
        rhsS = p**n * H**2 * (p * s * (n * (n + 2) * G + (2 * n + 3) * (y - 2) * Gp + (y**2 - 4 * y + 8) * Gpp)
                              + s**2 * ((2 * n + 6) * Gp + (2 * y - 4) * Gpp) - 8 * p**2 * Gp)
        print(f'  (S) n = {n}', ok(lhsS - rhsS, lhsS, P))

# (CF) symbolic, general D
Ds = sp.Symbol('D')
t = sp.Symbol('t', negative=True); x = sp.symbols('x1:4')
Hs = sp.Symbol('H', positive=True)
a = -1 / (Hs * t)
g = sp.Function('g')(t, *x)
lapg = lambda e: sum(sp.diff(e, xi, 2) for xi in x)
boxg = -sp.diff(g, t, 2) / a**2 - (Ds - 2) * Hs / a * sp.diff(g, t) + lapg(g) / a**2
lhs = -sp.diff(a**(Ds / 2 - 1) * g, t, 2) + lapg(a**(Ds / 2 - 1) * g)
rhs = a**(Ds / 2 + 1) * (boxg - Ds * (Ds - 2) * Hs**2 / 4 * g)
print('(CF) d^2[a^{D/2-1} g] = a^{D/2+1}(Box - D(D-2)H^2/4) g, general D:', sp.simplify(sp.expand(lhs - rhs)) == 0)
