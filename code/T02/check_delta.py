"""check_delta.py -- Task T02: delta-function content of mixed derivatives d_mu d'_nu of iDelta_A, F(y), iDelta_B,
iDelta_C and of the rescaled flat propagator iDelta_cf = (aa')^(D/2-1) F(y)  (B (60) = KW07 (I.52), and its use on
iDelta_cf in B (64)-(71)).

Purpose
    Independent code check of the section "Delta-function rules" of chapter T02 (adapted from the prior audit's
    code/03_three_point_setup/check_52.py; nothing is imported from there).

Checks
    (a) Kink lemma (symbolic): for G = g(|eta-eta'|) the distributional parts are
        [d0 d0' G]_sing = -2 g'(0) delta(deta),  [d0^2 G]_sing = +2 g'(0) delta(deta),  no delta in d0 d'_j, d_i d'_0, d_i d'_j.
    (b) Nascent delta, numerically.  At fixed delta > 0 the singular part of d0 d0' G for G = f(eta,eta') g(y) is
            S_delta = -4 i delta a^2 H^2 f(eta,eta) g'(a^2 H^2 (r^2 + delta^2)) delta(deta).
        Its integral against e^{-r^2} over d^(D-1)x (radial, Omega_{D-2} r^(D-2) dr) is computed for
        delta = 1e-2, 1e-3, 1e-4 at a = 1.7 and a = 0.6, H = 0.8, D = 4.2, 5, 3.6, and compared with the predicted
        coefficient c of delta^D:  c = i a^(2-D) for F, A (leading + subleading terms), B, C;  c = i for (aa')^(D/2-1) F.
    (c) Three routes for the coefficient (symbolic, general D):
        route 1 (direct, as in (b)): i Gamma(D/2-1)(D/2-1)/Gamma(D/2) a^(2-D) = i a^(2-D);
        route 2 (field equations): flat d^2 iDelta_cf = i delta^D  =>  [d0 d0' iDelta_cf]_sing = +i delta^D;
                 D_cf F = i delta^D with D_cf = d(a^(D-2) eta d) - xi Rhat a^D  =>  [d0 d0' F]_sing = i a^(2-D) delta^D;
        consistency: (aa')^(D/2-1) * i a^(2-D) delta^D = i delta^D on the support eta = eta'.
    (d) With the KW07-printed first coefficient Gamma(D/2-1)/(D/2-1) the coefficient would be 2i a^(2-D)/(D-2).

Expected result
    (a) True; (b) ratios -> 1 (deviation O(delta)); (c) True; (d) 2i a^(2-D)/(D-2).
Runtime
    about 20 s.
"""
import sympy as sp
import mpmath as mp

print('== (a) kink lemma ==')
u, v, dl = sp.symbols('u v delta', real=True)
gg = sp.Function('g')
G = gg(sp.Abs(u - v))
mixed = sp.diff(G, u, v)
same = sp.diff(G, u, 2)
mixed_s = sp.diff(G, u, v).doit()
print('  d0 d0\' g(|deta|) =', mixed_s)
print('  d0^2   g(|deta|) =', same.doit())
print('  (sympy writes d sign(x)/dx = 2 DiracDelta(x); the coefficients are -2 g\'(0) and +2 g\'(0))')
x1, x2 = sp.symbols('x1 x2', real=True)
yy = (x1 - x2)**2 - (sp.Abs(u - v) - sp.I*dl)**2
print('  d0 d\'_j y, d_i d\'_0 y, d_i d\'_j y contain DiracDelta:',
      [sp.diff(yy, u, x2).has(sp.DiracDelta), sp.diff(yy, x1, v).has(sp.DiracDelta), sp.diff(yy, x1, x2).has(sp.DiracDelta)])
print('  d0 d0\' y contains DiracDelta:', sp.diff(yy, u, v).has(sp.DiracDelta))

print('== (b) nascent-delta numerics ==')
mp.mp.dps = 25


def gfuncs(Dm, nmax=6):
    """g(y) up to the normalization N = H^(D-2)/(4pi)^(D/2); returns dict name -> (g'(y), prefactor exponent p, label)
    where f(eta,eta) = a^p multiplies g (p = D-2 for the rescaled flat propagator)."""
    z = lambda y: y/4
    def dF(y): return mp.gamma(Dm/2 - 1)*(1 - Dm/2)*z(y)**(-Dm/2)/4
    def dA(y):
        s = dF(y) + mp.gamma(Dm/2 + 1)/(Dm/2 - 2)*(2 - Dm/2)*z(y)**(1 - Dm/2)/4
        for n in range(1, nmax):
            s += mp.gamma(n + Dm - 1)/(n*mp.gamma(n + Dm/2))*n*z(y)**(n - 1)/4 \
                 - mp.gamma(n + Dm/2 + 1)/((n - Dm/2 + 2)*mp.gamma(n + 2))*(n - Dm/2 + 2)*z(y)**(n - Dm/2 + 1)/4
        return s
    def dB(y):
        return dF(y) - mp.fsum(mp.gamma(n + Dm - 2)/mp.gamma(n + Dm/2)*n*z(y)**(n - 1)/4
                               - mp.gamma(n + Dm/2)/mp.gamma(n + 2)*(n - Dm/2 + 2)*z(y)**(n - Dm/2 + 1)/4 for n in range(nmax))
    def dC(y):
        return dF(y) + mp.fsum((n + 1)*mp.gamma(n + Dm - 3)/mp.gamma(n + Dm/2)*n*z(y)**(n - 1)/4
                               - (n - Dm/2 + 3)*mp.gamma(n + Dm/2 - 1)/mp.gamma(n + 2)*(n - Dm/2 + 2)*z(y)**(n - Dm/2 + 1)/4
                               for n in range(nmax))
    return {'F(y)': (dF, 0), 'A(y)': (dA, 0), 'B(y)': (dB, 0), 'C(y)': (dC, 0), "(aa')^(D/2-1)F": (dF, Dm - 2)}


def weight(Dm, an, Hn, dlt, dg, p):
    N = Hn**(Dm - 2)/(4*mp.pi)**(Dm/2)
    Om = 2*mp.pi**((Dm - 1)/2)/mp.gamma((Dm - 1)/2)
    S = lambda r: -4j*dlt*an**2*Hn**2*an**p*N*dg(an**2*Hn**2*(r**2 + dlt**2))
    return Om*mp.quad(lambda r: r**(Dm - 2)*mp.e**(-r**2)*S(r), [0, dlt, 10*dlt, 100*dlt, 1, mp.inf])


Hn = mp.mpf('0.8')
for Dn in ('4.2', '5', '3.6'):   # D = 4 itself is avoided: the 2nd coefficient of A(y) has a pole there
    Dm = mp.mpf(Dn)
    for an in (mp.mpf('1.7'), mp.mpf('0.6')):
        rows = []
        for name, (dg, p) in gfuncs(Dm).items():
            pred = 1j*an**(2 - Dm) if p == 0 else 1j
            rats = [weight(Dm, an, Hn, mp.mpf(d), dg, p)/pred for d in ('1e-2', '1e-3', '1e-4')]
            rows.append(f'{name}: ' + ', '.join(mp.nstr(mp.re(x), 6) for x in rats))
        print(f'  D={Dn}, a={an}:  [integral / predicted coefficient] for delta=1e-2,1e-3,1e-4')
        for rw in rows:
            print('     ', rw)

print('== (c) three routes for the coefficient (symbolic) ==')
D, a, ap = sp.symbols('D a ap', positive=True)
route1 = sp.I*sp.gamma(D/2 - 1)*(D/2 - 1)/sp.gamma(D/2)*a**(2 - D)
print('  route 1 (direct, c0 = Gamma(D/2-1)):  coefficient =', sp.simplify(sp.gammasimp(route1)))
# route 2: -a^(D-2) [d0^2 F]_sing = i delta^D and [d0 d0' F]_sing = -[d0^2 F]_sing
route2_F = sp.I/a**(D - 2)
route2_cf = sp.I
print('  route 2 (field equations): [d0d0\'F]_sing =', route2_F, ';  [d0d0\' iDelta_cf]_sing =', route2_cf)
print('  route 1 == route 2 for F:', sp.simplify(sp.gammasimp(route1 - route2_F)) == 0)
print('  (aa\')^(D/2-1) * i a^(2-D) at a\'=a equals i:', sp.simplify(((a*ap)**(D/2 - 1)*route2_F).subs(ap, a) - route2_cf) == 0)

print('== (d) coefficient with the KW07-printed first coefficient Gamma(D/2-1)/(D/2-1) ==')
alt = sp.I*sp.gamma(D/2 - 1)/(D/2 - 1)*(D/2 - 1)/sp.gamma(D/2)*a**(2 - D)
print('  coefficient =', sp.simplify(sp.gammasimp(alt)))
