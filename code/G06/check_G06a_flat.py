"""
check_G06a_flat.py -- G06 part (a): the one-loop self-mass of the conformal scalar in FLAT
space, de Donder gauge, dimensional regularization, computed independently of the
papers' de Sitter bookkeeping.

Inputs (paper-given, ledger-confirmed):
  * rescaled-frame vertices: conformal  L_3 = -kappa~ phi^2 R1,  R1 = d_mu d_nu h^{mu nu} - d^2 h
    (A (24)-(25) = B (19), kappa~ = (D-2) kappa/(8(D-1)));  kinetic  L_K3 = (kappa/2) hbar^{mu nu}
    d_mu phi d_nu phi, hbar = h - eta h/2  (B (21) with coupling kappa, T18-1);
  * definition (13): -iM^2(x;x') = < i dS/dphi(x) i dS/dphi(x') >_0 ;
  * flat graviton propagator B (179) = H -> 0 of (40)-(48):
        i[mu nu Delta rho sigma] = [2 eta_mu(rho eta_sigma)nu - 2/(D-2) eta_mu nu eta_rho sigma] G,
        G = iDelta_flat = Gamma(D/2-1)/(4 pi^{D/2} Dx^{D-2})   (B (175)), d^2 G = i delta^D.

Checks:
  (1) sum_I T^I of (42)-(44) equals the de Donder tensor of (179) (D = 4..7), and the printed
      A, B, C of (46)-(48) behave as F(y) [1 + O(y)] at short distance, with
      (aa')^{D/2-1} F(y) = G exactly: the dS graviton propagator is (aa')^{1-D/2} x flat.
  (2) Brute-force position-space contraction at D = 4 and D = 5, with x and x' as separate
      coordinates and two GENERIC functions g_s(Dx^2) (scalar line) and g_h(Dx^2) (graviton line):
        CC-CC  = -4 kappa~^2 g_s * (-2(D-1)/(D-2)) (d^2)^2 g_h
        KK     = -kappa^2 d^2 [ g_h d^2 g_s ]
        3K = K3 = -4 kappa kappa~ d_mu [ d_nu g_s d^mu d^nu g_h - d^mu g_s d^2 g_h ]
      (identities, so they hold distributionally before d^2 G = i delta is used).
  (3) Dimensional regularization: CC-CC = 8 kappa~^2 (D-1)/(D-2) G i d^2 delta and
      KK = -i kappa^2 d^2[G delta] vanish (coincident powers of G are zero in DR);
      cross = -4 kappa kappa~ d^2 (dG.dG)  (+ DR-zero contact terms) = -2 kappa kappa~ d^4 (G^2):
      kappa kappa~ p^4 times the bubble.  Exact-D localization: pole
        -i kappa kappa~ Gamma(D/2-1) mu^{D-4} d^4 delta^D / (4 pi^{D/2} (D-3)(D-4)),
      finite nonlocal part (kappa kappa~/(32 pi^4)) d^6 [ln(mu^2 Dx^2)/Dx^2] at D = 4,
      = -6144 kappa kappa~/((4pi)^4 Dx^8) for x != x'.
  (4) Momentum-space numerators (explicit vectors, D = 4..7): CC k^4-type, KK 4 p^2 l^2,
      cross 4[(p.k)(l.k) - k^2 p.l] = p^4 + (terms with k^2 or l^2): scaleless / bubble.
Expected: every check prints True.  Runtime: about 1-2 min.
"""
import itertools
import sympy as sp
import mpmath as mp

ok_all = True


def report(name, ok):
    global ok_all
    ok_all = ok_all and bool(ok)
    print(f'  [{ "True" if ok else "FALSE"}] {name}')


Dsym = sp.Symbol('D')

# ---------------------------------------------------------------- (1)
print('(1) graviton propagator: de Sitter -> flat')
for D in range(4, 8):
    eta = sp.diag(*([-1] + [1] * (D - 1)))
    d0 = [1] + [0] * (D - 1)
    etab = eta + sp.Matrix(D, D, lambda i, j: d0[i] * d0[j])   # eta-bar (spatial)
    def sym2(A, B):
        return lambda m, n, r, s: sp.Rational(1, 2) * (A(m, r) * B(s, n) + A(m, s) * B(r, n))
    ok = True
    for m, n, r, s in itertools.product(range(D), repeat=4):
        TA = 2 * sp.Rational(1, 2) * (etab[m, r] * etab[s, n] + etab[m, s] * etab[r, n]) \
            - sp.Rational(2, D - 3) * etab[m, n] * etab[r, s]
        # -4 delta^0_(mu etabar_nu)(rho delta^0_sigma): symmetrize over (mu nu) and (rho sigma)
        TB = 0
        for (a, b) in [(m, n), (n, m)]:
            for (c, e) in [(r, s), (s, r)]:
                TB += d0[a] * etab[b, c] * d0[e]
        TB = -4 * TB / 4
        TC = sp.Rational(2, (D - 3) * (D - 2)) * ((D - 3) * d0[m] * d0[n] + etab[m, n]) * \
            ((D - 3) * d0[r] * d0[s] + etab[r, s])
        flat = (eta[m, r] * eta[s, n] + eta[m, s] * eta[r, n]) - sp.Rational(2, D - 2) * eta[m, n] * eta[r, s]
        if sp.simplify(TA + TB + TC - flat) != 0:
            ok = False
    report(f'D={D}: T^A + T^B + T^C (42)-(44) = 2 eta_mu(rho eta_sigma)nu - 2/(D-2) eta eta  (179)', ok)

# leading short-distance behaviour of (46)-(48) at non-integer D, truncated series (n <= 40)
mp.mp.dps = 40
def A_dS(yv, D):   # in units H^{D-2}/(4pi)^{D/2}; k ln(aa') dropped (it is O(y^{D/2-1}) relative)
    s = mp.gamma(D / 2 - 1) * (4 / yv)**(D / 2 - 1) + mp.gamma(D / 2 + 1) / (D / 2 - 2) * (4 / yv)**(D / 2 - 2) \
        - mp.pi * mp.cot(mp.pi * D / 2) * mp.gamma(D - 1) / mp.gamma(D / 2)
    for n in range(1, 41):
        s += (mp.gamma(n + D - 1) / (n * mp.gamma(n + D / 2)) * (yv / 4)**n
              - mp.gamma(n + D / 2 + 1) / ((n - D / 2 + 2) * mp.gamma(n + 2)) * (yv / 4)**(n - D / 2 + 2))
    return s
def F_dS(yv, D):
    return mp.gamma(D / 2 - 1) * (4 / yv)**(D / 2 - 1)
def B_dS(yv, D):
    s = F_dS(yv, D)
    for n in range(0, 41):
        s -= (mp.gamma(n + D - 2) / mp.gamma(n + D / 2) * (yv / 4)**n
              - mp.gamma(n + D / 2) / mp.gamma(n + 2) * (yv / 4)**(n - D / 2 + 2))
    return s
def C_dS(yv, D):
    s = F_dS(yv, D)
    for n in range(0, 41):
        s += ((n + 1) * mp.gamma(n + D - 3) / mp.gamma(n + D / 2) * (yv / 4)**n
              - (n - D / 2 + 3) * mp.gamma(n + D / 2 - 1) / mp.gamma(n + 2) * (yv / 4)**(n - D / 2 + 2))
    return s
for D in [mp.mpf('4.3'), mp.mpf('5.4')]:
    for nm, fn in [('A', A_dS), ('B', B_dS), ('C', C_dS)]:
        r1 = fn(mp.mpf('1e-4'), D) / F_dS(mp.mpf('1e-4'), D) - 1
        r2 = fn(mp.mpf('1e-6'), D) / F_dS(mp.mpf('1e-6'), D) - 1
        print(f'      D={float(D)}: {nm}(y)/F(y) - 1 at y=1e-4, 1e-6: {mp.nstr(r1, 5)}, {mp.nstr(r2, 5)}')
        report(f'D={float(D)}: {nm}(y)/F(y) -> 1 as y -> 0 (printed (46)-(48))', abs(r2) < 1e-3 and abs(r2) < abs(r1))
# (aa')^{D/2-1} F(y) = flat G, symbolically
aa, H, Dx2 = sp.symbols('aa H Dx2', positive=True)
Fsym = H**(Dsym - 2) / (4 * sp.pi)**(Dsym / 2) * sp.gamma(Dsym / 2 - 1) * (4 / (aa * H**2 * Dx2))**(Dsym / 2 - 1)
Gsym = sp.gamma(Dsym / 2 - 1) / (4 * sp.pi**(Dsym / 2) * Dx2**(Dsym / 2 - 1))
report("(aa')^{D/2-1} F(y) = Gamma(D/2-1)/(4 pi^{D/2} Dx^{D-2}) exactly in D (y = aa' H^2 Dx^2)",
       sp.simplify(sp.powsimp(sp.expand_power_base(aa**(Dsym / 2 - 1) * Fsym / Gsym, force=True), force=True)) == 1)

# ---------------------------------------------------------------- (2)
print('(2) brute-force position-space contractions with generic g_s, g_h (x, x\' separate)')
kap, kt = sp.symbols('kappa kappat')   # kappat = kappa~


def brute(D):
    X = sp.symbols(f'x0:{D}')
    Xp = sp.symbols(f'xp0:{D}')
    eta = [-1] + [1] * (D - 1)
    s = sum(eta[i] * (X[i] - Xp[i])**2 for i in range(D))
    gs = sp.Function('g_s')(s)
    gh = sp.Function('g_h')(s)
    def P(m, n, r, q):        # upper-index de Donder tensor (eta diagonal, eta^{mm} = eta_{mm})
        e = lambda i, j: eta[i] if i == j else 0
        return e(m, r) * e(q, n) + e(m, q) * e(r, n) - sp.Rational(2, D - 2) * e(m, n) * e(r, q)
    def tr2(T, m, n, r, q):   # trace-reverse the second pair
        e = lambda i, j: eta[i] if i == j else 0
        return T(m, n, r, q) - sp.Rational(1, 2) * e(r, q) * sum(eta[a] * T(m, n, a, a) for a in range(D))
    def tr1(T, m, n, r, q):
        e = lambda i, j: eta[i] if i == j else 0
        return T(m, n, r, q) - sp.Rational(1, 2) * e(m, n) * sum(eta[a] * T(a, a, r, q) for a in range(D))
    d = lambda f, i: sp.diff(f, X[i])
    dp = lambda f, i: sp.diff(f, Xp[i])
    box = lambda f: sum(eta[i] * sp.diff(f, X[i], 2) for i in range(D))
    def Pi(f, m, n, prime=False):   # Pi_{mu nu}(d) f with lower indices
        dd = dp if prime else d
        bb = sum(eta[i] * dd(dd(f, i), i) for i in range(D))
        return dd(dd(f, m), n) - (eta[m] if m == n else 0) * bb
    # ---- CC-CC:  i^2 (-2 kt)^2 g_s Pi_mn(d) Pi'_rq(d') P^{mnrq} g_h
    cc = 0
    for m, n, r, q in itertools.product(range(D), repeat=4):
        c = P(m, n, r, q)
        if c != 0:
            cc += c * Pi(Pi(gh, r, q, prime=True), m, n)
    cc = -4 * kt**2 * gs * cc
    cc_claim = -4 * kt**2 * gs * sp.Rational(-2 * (D - 1), D - 2) * box(box(gh))
    # ---- KK: i^2 (-kappa)^2 d_m d'_r [ d_n d'_q g_s  Pbar^{mnrq} g_h ]
    Pbar = lambda m, n, r, q: tr1(lambda a, b, c_, e_: tr2(P, a, b, c_, e_), m, n, r, q)
    kk = 0
    for m, n, r, q in itertools.product(range(D), repeat=4):
        c = Pbar(m, n, r, q)
        if c != 0:
            kk += c * d(dp(dp(d(gs, n), q) * gh, r), m)
    kk = -kap**2 * kk
    kk_claim = -kap**2 * box(gh * box(gs))
    # ---- cross, 3K ordering (conformal vertex at x, kinetic at x'):
    #      i^2 (-2 kt)(-kappa) d'_r [ d'_q g_s  Pi_mn(d) <h^{mn}(x) hbar^{rq}(x')> ]
    P3K = lambda m, n, r, q: tr2(P, m, n, r, q)
    k3 = 0
    for r, q in itertools.product(range(D), repeat=2):
        inner = 0
        for m, n in itertools.product(range(D), repeat=2):
            c = P3K(m, n, r, q)
            if c != 0:
                inner += c * Pi(gh, m, n)
        k3 += dp(dp(gs, q) * inner, r)
    k3 = -2 * kap * kt * k3
    # ---- cross, K3 ordering (kinetic at x, conformal at x'):
    PK3 = lambda m, n, r, q: tr1(P, m, n, r, q)
    k3m = 0
    for m, n in itertools.product(range(D), repeat=2):
        inner = 0
        for r, q in itertools.product(range(D), repeat=2):
            c = PK3(m, n, r, q)
            if c != 0:
                inner += c * Pi(gh, r, q, prime=True)
        k3m += d(d(gs, n) * inner, m)
    k3m = -2 * kap * kt * k3m
    up = lambda i: eta[i]
    cross_claim_half = -4 * kap * kt * sum(
        d(sum(d(gs, n) * up(m) * up(n) * d(d(gh, m), n) for n in range(D)) - up(m) * d(gs, m) * box(gh), m)
        for m in range(D))
    res = {}
    for nm, a, b in [('CC-CC', cc, cc_claim), ('KK', kk, kk_claim), ('3K', k3, cross_claim_half),
                     ('K3', k3m, cross_claim_half)]:
        diff = sp.expand(a - b)
        if diff != 0:
            diff = sp.simplify(diff)
        res[nm] = (diff == 0)
    # pointwise with the true G (x != x'), numeric point
    tt = sp.Symbol('tt', positive=True)
    Gl = sp.Lambda(tt, sp.gamma(sp.Rational(D, 2) - 1) / (4 * sp.pi**sp.Rational(D, 2)) * tt**(-sp.Rational(D - 2, 2)))
    G = Gl(s)
    pt = {X[i]: v for i, v in enumerate([sp.Rational(1, 3), sp.Rational(7, 5), -sp.Rational(2, 3), 1, sp.Rational(1, 2)][:D])}
    pt.update({Xp[i]: v for i, v in enumerate([-sp.Rational(1, 4), sp.Rational(1, 7), sp.Rational(1, 2), -1, 0][:D])})
    subsG = lambda e: sp.simplify(e.replace(sp.Function('g_s'), Gl).replace(sp.Function('g_h'), Gl).doit().subs(pt))
    vals = {nm: subsG(e) for nm, e in [('CC-CC', cc), ('KK', kk), ('cross', k3 + k3m)]}
    dGdG = sum(eta[i] * d(G, i)**2 for i in range(D))
    vals['claim'] = sp.simplify((-4 * kap * kt * box(dGdG)).subs(pt))
    return res, vals


for D in (4, 5):
    res, vals = brute(D)
    for nm, okk in res.items():
        report(f'D={D}: {nm} identity with generic g_s, g_h', okk)
    report(f'D={D}: pointwise (true G, x != x\'): CC-CC = 0', vals['CC-CC'] == 0)
    report(f'D={D}: pointwise (true G, x != x\'): KK = 0', vals['KK'] == 0)
    report(f'D={D}: pointwise: 3K + K3 = -4 kappa kappa~ d^2(dG.dG)   value = {sp.nsimplify(vals["cross"])}',
           sp.simplify(vals['cross'] - vals['claim']) == 0)

# ---------------------------------------------------------------- (3)
print('(3) dimensional regularization, exact in D')
s, al, mu = sp.symbols('s alpha mu', positive=True)
radial = lambda g, D: 4 * s * sp.diff(g, s, 2) + 2 * D * sp.diff(g, s)   # d^2 g(Dx^2)
report('d^2 Dx^{-2 alpha} = 2 alpha (2 alpha + 2 - D) Dx^{-2 alpha - 2}',
       sp.simplify(radial(s**(-al), Dsym) - 2 * al * (2 * al + 2 - Dsym) * s**(-al - 1)) == 0)
# check the radial formula itself in explicit coordinates (D = 4, 5)
for D in (4, 5):
    X = sp.symbols(f'z0:{D}'); eta = [-1] + [1] * (D - 1)
    ss = sum(eta[i] * X[i]**2 for i in range(D)); g = sp.Function('g')
    lhs = sum(eta[i] * sp.diff(g(ss), X[i], 2) for i in range(D))
    rhs = radial(g(s), D).subs(s, ss)
    report(f'D={D}: d^2 g(Dx^2) = 4 Dx^2 g\'\' + 2D g\' (explicit coordinates)', sp.simplify((lhs - rhs).doit()) == 0)
cD = sp.gamma(Dsym / 2 - 1) / (4 * sp.pi**(Dsym / 2))
# dG.dG = cD^2 (D-2)^2 / Dx^{2D-2}
report('dG.dG = c_D^2 (D-2)^2 Dx^{-(2D-2)}  (radial: dG.dG = 4 Dx^2 G\'^2)',
       sp.simplify(4 * s * sp.diff(cD * s**(1 - Dsym / 2), s)**2 - cD**2 * (Dsym - 2)**2 * s**(1 - Dsym)) == 0)
# 1/Dx^{2D-2} = d^4 Dx^{-(2D-6)} / (4 (D-2)^2 (D-3)(D-4))
g6 = s**(3 - Dsym)
report('Dx^{-(2D-2)} = d^4 Dx^{-(2D-6)} / (4 (D-2)^2 (D-3)(D-4))',
       sp.simplify(radial(radial(g6, Dsym), Dsym) / (4 * (Dsym - 2)**2 * (Dsym - 3) * (Dsym - 4)) - s**(1 - Dsym)) == 0)
# local part: replace Dx^{-(2D-6)} -> mu^{D-4} Dx^{-(D-2)}, with d^2 Dx^{-(D-2)} = (4 pi^{D/2}/Gamma(D/2-1)) i delta
# cross = -4 kk~ d^2 (dG.dG) ->  pole coefficient (of i kappa kappa~ d^4 delta^D):
pole = -4 * cD**2 * (Dsym - 2)**2 / (4 * (Dsym - 2)**2 * (Dsym - 3) * (Dsym - 4)) * 4 * sp.pi**(Dsym / 2) / sp.gamma(Dsym / 2 - 1)
claim = -sp.gamma(Dsym / 2 - 1) / (4 * sp.pi**(Dsym / 2) * (Dsym - 3) * (Dsym - 4))
report('flat cross pole = -i kappa kappa~ Gamma(D/2-1) mu^{D-4} d^4 delta^D/(4 pi^{D/2}(D-3)(D-4))',
       sp.simplify(pole - claim) == 0)
# translate to the papers' +i kappa^2 a^2 d1 Box^2 delta, d1 = H^{D-4}/(4pi)^{D/2} Gamma(D/2)/((D-4)(D-3)) b1:
# at short distance a^2 Box^2 delta = a^{-2} d^4 delta, kernel = (aa')^{1-D/2} x flat, mu = a H/2 (x = y/4)
b1 = sp.simplify(claim * (Dsym - 2) / (8 * (Dsym - 1)) * (4 * sp.pi)**(Dsym / 2) * 2**(4 - Dsym)
                 / (sp.gamma(Dsym / 2) / ((Dsym - 4) * (Dsym - 3))))
report(f'flat d1 bracket (kappa kappa~ = (D-2) kappa^2/(8(D-1)), mu = aH/2): b1 = {sp.simplify(b1)} = -1/(D-1)',
       sp.simplify(b1 + 1 / (Dsym - 1)) == 0)
ep = sp.Symbol('epsilon')
d1lau = sp.series((sp.gamma(Dsym / 2) / ((Dsym - 4) * (Dsym - 3)) * b1).subs(Dsym, 4 + ep), ep, 0, 1).removeO()
print('      Laurent of flat d1 (units H^{D-4}/(4pi)^{D/2}):', sp.simplify(sp.expand(d1lau)))
report('flat d1 = -1/(3(D-4)) + 5/18 + gamma/6 + O(D-4)',
       sp.simplify(sp.expand(d1lau) - (-sp.Rational(1, 3) / ep + sp.Rational(5, 18) + sp.EulerGamma / 6)) == 0)
# finite nonlocal part at D = 4: -kk~ cD^2/((D-3)) d^6 [(Dx^{-(2D-6)} - mu^{D-4} Dx^{-(D-2)})/(D-4)]
fin = sp.limit((s**(3 - Dsym) - mu**(Dsym - 4) * s**(1 - Dsym / 2)) / (Dsym - 4), Dsym, 4)
report('lim_{D->4} (Dx^{-(2D-6)} - mu^{D-4} Dx^{-(D-2)})/(D-4) = -ln(mu^2 Dx^2)/(2 Dx^2)',
       sp.simplify(fin + sp.log(mu**2 * s) / (2 * s)) == 0)
coef = sp.simplify((-cD**2 / (Dsym - 3)).subs(Dsym, 4) * (-sp.Rational(1, 2)))
report(f'finite nonlocal flat cross = {coef} kappa kappa~ d^6[ln(mu^2 Dx^2)/Dx^2] = kappa kappa~/(32 pi^4) d^6[...]',
       sp.simplify(coef - 1 / (32 * sp.pi**4)) == 0)
d6 = radial(radial(radial(sp.log(s) / s, 4), 4), 4)
report(f'd^6 [ln Dx^2/Dx^2] = {sp.simplify(d6 * s**4)}/Dx^8 at D=4 (x != x\')', sp.simplify(d6 * s**4 + 768) == 0)
G4 = 1 / (4 * sp.pi**2 * s)
direct = -4 * radial(4 * s * sp.diff(G4, s)**2, 4)
report(f'-4 d^2(dG.dG) at D=4 = {sp.simplify(direct * s**4 * (4*sp.pi)**4)}/((4pi)^4 Dx^8) = (1/(32pi^4)) d^6[ln/Dx^2]',
       sp.simplify(direct - coef * d6) == 0 and sp.simplify(direct * s**4 * (4 * sp.pi)**4 + 6144) == 0)
# p^4 x bubble: dG.dG = (1/2) d^2(G^2) - G d^2 G
Gs = cD * s**(1 - Dsym / 2)
report('dG.dG = (1/2) d^2 (G^2) - G d^2 G  (so cross = -2 kappa kappa~ d^4 (G^2) + DR-zero contact)',
       sp.simplify(4 * s * sp.diff(Gs, s)**2 - (radial(Gs**2, Dsym) / 2 - Gs * radial(Gs, Dsym))) == 0)

# ---------------------------------------------------------------- (4)
print('(4) momentum-space numerators, explicit vectors (D = 4..7)')
import random
random.seed(6)
for D in range(4, 8):
    eta = [-1] + [1] * (D - 1)
    dot = lambda a, b: sum(eta[i] * a[i] * b[i] for i in range(D))
    p = [sp.Rational(random.randint(-9, 9), random.randint(1, 5)) for _ in range(D)]
    k = [sp.Rational(random.randint(-9, 9), random.randint(1, 5)) for _ in range(D)]
    l = [p[i] + k[i] for i in range(D)]
    e = lambda i, j: eta[i] if i == j else 0
    Pdn = lambda m, n, r, q: e(m, r) * e(q, n) + e(m, q) * e(r, n) - sp.Rational(2, D - 2) * e(m, n) * e(r, q)
    up = lambda v: [eta[i] * v[i] for i in range(D)]
    pu, lu, ku = up(p), up(l), up(k)
    T = lambda m, n: pu[m] * lu[n] + pu[n] * lu[m] - (eta[m] if m == n else 0) * dot(p, l)   # upper
    Pi = lambda m, n: ku[m] * ku[n] - (eta[m] if m == n else 0) * dot(k, k)                 # upper
    TPT = sum(T(m, n) * Pdn(m, n, r, q) * T(r, q) for m, n, r, q in itertools.product(range(D), repeat=4))
    PiPPi = sum(Pi(m, n) * Pdn(m, n, r, q) * Pi(r, q) for m, n, r, q in itertools.product(range(D), repeat=4))
    TPPi = sum(T(m, n) * Pdn(m, n, r, q) * Pi(r, q) for m, n, r, q in itertools.product(range(D), repeat=4))
    report(f'D={D}: T.P.T = 4 p^2 l^2 (KK numerator -> p^2/k^2, scaleless)', TPT == 4 * dot(p, p) * dot(l, l))
    report(f'D={D}: Pi.P.Pi = -2(D-1)/(D-2) k^4 (CC numerator -> k^2/l^2, scaleless)',
           PiPPi == sp.Rational(-2 * (D - 1), D - 2) * dot(k, k)**2)
    report(f'D={D}: T.P.Pi = 4[(p.k)(l.k) - k^2 p.l] = 4[(p.k)^2 - p^2 k^2]',
           TPPi == 4 * (dot(p, k) * dot(l, k) - dot(k, k) * dot(p, l)) and TPPi == 4 * (dot(p, k)**2 - dot(p, p) * dot(k, k)))
p2, k2, l2 = sp.symbols('p2 k2 l2')
gram = ((l2 - p2 - k2) / 2)**2 - p2 * k2
rem = sp.expand(gram - p2**2 / 4)
report('(p.k)^2 - p^2 k^2 = p^4/4 + (terms each containing k^2 or l^2)  =>  cross ~ p^4 x bubble',
       sp.expand(rem.subs({k2: 0, l2: 0})) == 0)

print()
print('ALL CHECKS PASSED' if ok_all else 'SOME CHECK FAILED')
