"""check_verifier.py -- Task T02, verification pass: independent cross-checks by routes that differ from the
deriver's scripts (check_tensor.py, check_series.py, check_delta.py).  Nothing is imported from those scripts.

Purpose
    Re-check the key T02 results by other methods, and record the bookkeeping behind the hand-off to T14/T15.

Equations checked
    (a) A (37), (41), (44)-(46) [= B (35), (39), (42)-(44) = KW07 (I.16), (I.22)-(I.25)] for SYMBOLIC D:
        P_I . T^J = 0 (I != J), sum_I P_I . T^I = identity, sum_I T^I = flat de Donder tensor of B (179).
        Method: every operator is rotation invariant, so it acts block-diagonally on a symmetric X_ab split into
        the scalar pair (X_00, t = X_kk), the vector X_0i and the traceless spatial part S_ij.  Each map is built
        from its index definition acting on these blocks (second pair raised with eta), with D symbolic.
        Negative control: 2/(D-2) instead of 2/(D-3) in T^A.
    (b) A (48)-(50) [= B (46)-(48)] against closed forms (no recursion used):
        B and C series with iDelta_cf -> F(y) versus the Bunch-Davies propagators
        Gamma(h+)Gamma(h-)/Gamma(D/2) 2F1(h+, h-; D/2; 1 - y/4), h+- = (D-1)/2 +- nu, nu^2 = (D-1)^2/4 - m^2/H^2,
        i.e. KW07 (I.29)-(I.30) (units N = H^(D-2)/(4 pi)^(D/2)), at D = 4.37, 3.21, 5.6, 2.7 and z = y/4 = 0.05, 0.31, 0.77.
        A(y): the massive propagator minus its 1/mu pole, (D-1)Gamma(D-1)/(mu Gamma(D/2)), tends (mu -> 0) to A(y)/N
        up to a y-INDEPENDENT constant.  This fixes the y dependence of A(y), including the first coefficient
        Gamma(D/2-1) (KW07's printed Gamma(D/2-1)/(D/2-1) would leave a y-dependent difference; shown).
    (c) The delta coefficients of d0 d0' G from the canonical mode Wronskian (no kink lemma, no nascent delta):
        [d0 d0' G]_delta = W(eta) delta^D with W = u u*' - u' u*.  Physical CC mode a^(1-D/2) e^{-ik eta}/sqrt(2k):
        W = i a^(2-D) (A, B, C, F line of the rule); rescaled mode e^{-ik eta}/sqrt(2k): W = i (flat line).
        B-type Bunch-Davies Hankel mode (m^2 = (D-2)H^2), numerically: W = i a^(2-D), and it solves the D_B mode equation.
    (d) Hand-off bookkeeping (not a T02 target): the identity d0 d0'[phi(eta,eta') delta(deta)]
        = -phi_d d0^2 delta - phi_d' d0 delta (phi_d(eta) = phi(eta,eta)), checked against test functions u(eta)v(eta'),
        and the resulting inner-delta localized parts of the 2nd and 9th terms of B (62) and of the delta term in the
        third line of B (69), at D = 4, compared with the printed final lines of B (64), (66), (69).
        Basis of operators acting on delta^4: [a^2 Box, H a d0, Lap, H^2 a^2], with -d0^2 = a^2 Box + (D-2) H a d0 - Lap.

Expected result
    (a) all True, negative control False; (b) differences ~1e-38 (B, C) and a y-independent constant (A);
    (c) W/(i a^(2-D)) = 1 and W = i; (d) identity True; the printed lines contain extra H^2 a^2 terms
    (and B (69) lacks the -6 H a d0 term from d0 acting on ln(aa')), as listed.
Runtime
    about 3 s.
"""
import sympy as sp
import mpmath as mp

print('== (a) tensor algebra for symbolic D (rotation blocks) ==')
D = sp.symbols('D')
Ds = D - 1                                   # number of spatial dimensions
x0, xt, xv, xs = sp.symbols('x0 xt xv xs')   # X_00, trace X_kk, vector X_0i, traceless S_ij (block amplitudes)
half = sp.Rational(1, 2)


def raise2(X):                                # X^{gd} = eta^{ga} eta^{db} X_ab
    return {'00': X['00'], 't': X['t'], 'v': -X['v'], 'S': X['S']}


def T_A(X, c=None):                           # 2 etabar_r(g etabar_d)s X^{gd} - c etabar_rs etabar_gd X^{gd}
    c = 2/(D - 3) if c is None else c
    Xu = raise2(X)                            # spatial block: 2 S_ij + delta_ij (2t/Ds - c t)
    return {'00': 0, 't': sp.simplify(Ds*(2*Xu['t']/Ds - c*Xu['t'])), 'v': 0, 'S': 2*Xu['S']}


def T_B(X):                                   # -4 d0_(r etabar_s)(g d0_d) X^{gd} -> 0i component -2 X^{i0}
    return {'00': 0, 't': 0, 'v': -2*raise2(X)['v'], 'S': 0}


def T_C(X):                                   # 2/((D-2)(D-3)) f_rs f_gd X^{gd}, f = (D-3) d0 d0 + etabar
    Xu = raise2(X)
    s = (D - 3)*Xu['00'] + Xu['t']
    c = 2/((D - 2)*(D - 3))
    return {'00': c*s*(D - 3), 't': c*s*Ds, 'v': 0, 'S': 0}


def P_A(Z):                                   # 1/2 dbar dbar(sym) - 1/4 eta_mn eta^rs - 1/(2(D-3)) (d0)^4
    tr = -Z['00'] + Z['t']
    return {'00': sp.simplify(tr/4 - Z['00']/(2*(D - 3))), 't': sp.simplify(Z['t']/2 - Ds*tr/4),
            'v': 0, 'S': half*Z['S']}


def P_B(Z):                                   # d0_(m dbar_n)^(r d^s)_0 -> 1/2 Z_{i0}
    return {'00': 0, 't': 0, 'v': half*Z['v'], 'S': 0}


def P_C(Z):                                   # (D-2)/(2(D-3)) (d0)^4
    return {'00': (D - 2)/(2*(D - 3))*Z['00'], 't': 0, 'v': 0, 'S': 0}


X = {'00': x0, 't': xt, 'v': xv, 'S': xs}
Ps, Ts = {'A': P_A, 'B': P_B, 'C': P_C}, {'A': T_A, 'B': T_B, 'C': T_C}
off_ok, tot = True, {k: sp.Integer(0) for k in X}
for I, P in Ps.items():
    for J, T in Ts.items():
        W = {k: sp.simplify(sp.sympify(v)) for k, v in P(T(X)).items()}
        if I != J:
            off_ok = off_ok and all(v == 0 for v in W.values())
        else:
            print(f'  P_{I} T^{J} X = {W}')
            tot = {k: sp.simplify(tot[k] + W[k]) for k in X}
print('  P_I T^J = 0 for I != J (symbolic D):', off_ok)
print('  sum_I P_I T^I = identity (symbolic D):', all(sp.simplify(tot[k] - X[k]) == 0 for k in X))
Xu = raise2(X)
trX = -Xu['00'] + Xu['t']
flat = {'00': 2*X['00'] + 2*trX/(D - 2), 't': 2*X['t'] - 2*Ds*trX/(D - 2), 'v': 2*X['v'], 'S': 2*X['S']}
Tsum = {k: sp.simplify(sp.sympify(T_A(X)[k]) + T_B(X)[k] + T_C(X)[k]) for k in X}
print('  T^A + T^B + T^C = flat de Donder tensor of B (179) (symbolic D):', all(sp.simplify(Tsum[k] - flat[k]) == 0 for k in X))
bad = {k: sp.simplify(sp.sympify(P_A(T_A(X, 2/(D - 2)))[k]) + P_B(T_B(X))[k] + P_C(T_C(X))[k]) for k in X}
print('  negative control (2/(D-2) in T^A): identity holds?', all(sp.simplify(bad[k] - X[k]) == 0 for k in X))

print('== (b) A (48)-(50) against closed forms (mpmath, 40 digits) ==')
mp.mp.dps = 40


def Bser(Dm, z, nmax=600):
    return mp.gamma(Dm/2 - 1)*z**(1 - Dm/2) - mp.fsum(
        mp.gamma(n + Dm - 2)/mp.gamma(n + Dm/2)*z**n - mp.gamma(n + Dm/2)/mp.gamma(n + 2)*z**(n - Dm/2 + 2) for n in range(nmax))


def Cser(Dm, z, nmax=600):
    return mp.gamma(Dm/2 - 1)*z**(1 - Dm/2) + mp.fsum(
        (n + 1)*mp.gamma(n + Dm - 3)/mp.gamma(n + Dm/2)*z**n
        - (n - Dm/2 + 3)*mp.gamma(n + Dm/2 - 1)/mp.gamma(n + 2)*z**(n - Dm/2 + 2) for n in range(nmax))


def Aser(Dm, z, c0=None, nmax=600):
    c0 = mp.gamma(Dm/2 - 1) if c0 is None else c0
    s = c0*z**(1 - Dm/2) + mp.gamma(Dm/2 + 1)/(Dm/2 - 2)*z**(2 - Dm/2) - mp.pi*mp.cot(mp.pi*Dm/2)*mp.gamma(Dm - 1)/mp.gamma(Dm/2)
    return s + mp.fsum(mp.gamma(n + Dm - 1)/(n*mp.gamma(n + Dm/2))*z**n
                       - mp.gamma(n + Dm/2 + 1)/((n - Dm/2 + 2)*mp.gamma(n + 2))*z**(n - Dm/2 + 2) for n in range(1, nmax))


def bd(Dm, mu, z):
    nu = mp.sqrt((Dm - 1)**2/4 - mu)
    hp, hm = (Dm - 1)/2 + nu, (Dm - 1)/2 - nu
    return mp.gamma(hp)*mp.gamma(hm)/mp.gamma(Dm/2)*mp.hyp2f1(hp, hm, Dm/2, 1 - z)


zs = (mp.mpf('0.05'), mp.mpf('0.31'), mp.mpf('0.77'))
worst = 0
for Dm in (mp.mpf('4.37'), mp.mpf('3.21'), mp.mpf('5.6'), mp.mpf('2.7')):
    for z in zs:
        worst = max(worst, abs(Bser(Dm, z) - bd(Dm, Dm - 2, z))/abs(Bser(Dm, z)),
                    abs(Cser(Dm, z) - bd(Dm, 2*(Dm - 3), z))/abs(Cser(Dm, z)))
print('  B, C series (iDelta_cf -> F) vs 2F1 Bunch-Davies forms, max relative difference over 4 D x 3 z:', mp.nstr(worst, 3))
for Dm in (mp.mpf('4.37'), mp.mpf('3.21')):
    pole = (Dm - 1)*mp.gamma(Dm - 1)/mp.gamma(Dm/2)
    mu = mp.mpf('1e-14')
    d_ok = [bd(Dm, mu, z) - pole/mu - Aser(Dm, z) for z in zs]
    d_kw = [bd(Dm, mu, z) - pole/mu - Aser(Dm, z, c0=mp.gamma(Dm/2 - 1)/(Dm/2 - 1)) for z in zs]
    print(f'  D={mp.nstr(Dm, 4)}: [massive - pole/mu - A/N] at z = 0.05, 0.31, 0.77 (mu=1e-14):',
          [mp.nstr(d, 10) for d in d_ok], ' spread', mp.nstr(max(d_ok) - min(d_ok), 2))
    print('           same with the KW07-printed first coefficient:', [mp.nstr(d, 6) for d in d_kw])

print('== (c) delta coefficients from the mode Wronskian ==')
et = sp.Symbol('eta', negative=True)
k, H, Dd = sp.symbols('k H D', positive=True)
a = -1/(H*et)
u = a**(1 - Dd/2)*sp.exp(-sp.I*k*et)/sp.sqrt(2*k)
W = sp.simplify(u*sp.diff(sp.conjugate(u), et) - sp.diff(u, et)*sp.conjugate(u))
print('  physical CC mode:  W / a^(2-D) =', sp.simplify(W/a**(2 - Dd)))
ut = sp.exp(-sp.I*k*et)/sp.sqrt(2*k)
print('  rescaled mode:     W =', sp.simplify(ut*sp.diff(sp.conjugate(ut), et) - sp.diff(ut, et)*sp.conjugate(ut)))
mp.mp.dps = 30
for (Dm, Hn, kk, e) in ((mp.mpf('4.3'), mp.mpf('0.7'), mp.mpf('1.9'), mp.mpf('-0.83')),
                        (mp.mpf('3.6'), mp.mpf('1.3'), mp.mpf('0.4'), mp.mpf('-2.2'))):
    nu = (Dm - 3)/2
    f = lambda t: mp.sqrt(mp.pi)/2*Hn**((Dm - 2)/2)*(-t)**((Dm - 1)/2)*mp.hankel1(nu, -kk*t)
    fc = lambda t: mp.conj(f(t))
    an = -1/(Hn*e)
    Wn = f(e)*mp.diff(fc, e) - mp.diff(f, e)*fc(e)
    res = mp.diff(lambda t: (-1/(Hn*t))**(Dm - 2)*mp.diff(f, t), e) + an**(Dm - 2)*kk**2*f(e) + (Dm - 2)*Hn**2*an**Dm*f(e)
    print(f'  B-type Bunch-Davies mode, D={mp.nstr(Dm, 3)}: W/(i a^(2-D)) = {mp.nstr(Wn/(1j*an**(2 - Dm)), 12)};'
          f'  D_B mode-equation residual {mp.nstr(abs(res), 3)}')

print('== (d) hand-off bookkeeping (T14/T15): inner-delta localization, D = 4 ==')
t = sp.Symbol('t', real=True)
uu, phid = sp.Function('u')(t), sp.Function('phi_d')(t)
# <d0 d0'[phi delta], u v> = int phi_d u' v' = -int (phi_d u')' v ;  <-phi_d d0^2 delta - phi_d' d0 delta, u v> = int[-(phi_d u)'' + (phi_d' u)'] v
lhs = -sp.diff(phid*sp.diff(uu, t), t)
rhs = -sp.diff(phid*uu, t, 2) + sp.diff(sp.diff(phid, t)*uu, t)
print('  d0 d0\'[phi(eta,eta\') delta] = -phi_d d0^2 delta - phi_d\' d0 delta (test functions):', sp.simplify(lhs - rhs) == 0)
# operators on delta^4 in the basis (a^2 Box, H a d0, Lap, H^2 a^2);  -d0^2 = a^2 Box + 2 H a d0 - Lap  (D = 4)
md02 = sp.Matrix([1, 2, -1, 0])
d0 = sp.Matrix([0, 1, 0, 0])   # 'H a d0' slot; phi_d' d0 = (phi_d'/(H a)) * (H a d0)
L = sp.Symbol('L')             # ln(aa') at coincidence = 2 ln a
# 9th term:  -kappa^2 C_C d0d0'[iDelta_C(x;x) i delta], iDelta_C(x;x) -> H^2/(4pi)^2, C_C = 4 ; unit i kappa^2 H^2/(4pi)^2
ninth = -4*md02
print('  9th term, inner delta only  [a^2Box, Had0, Lap, H^2a^2]:', list(ninth), '   printed B (66):', [-4, -8, 4, 8],
      '(printed -4 H^2 a^2 Box read as -4 a^2 Box)')
# 2nd term, pi cot part: i kappa^2 C_A phi_d (-d0^2) with phi_d = -k pi cot (constant) ; unit -i kappa^2 C_A k pi cot
second = md02
print('  2nd term (pi cot part), inner delta only, unit -i kappa^2 C_A k pi cot:', list(second),
      '   printed B (64) at D=4 (a^{D/2} -> a^2):', [1, 2, -1, -2])
# B (69), third line: kappa^2 (3H^2/8pi^2) d0d0'[ln(aa') i delta^4]; phi_d = L = 2 ln a, phi_d' = 2 H a ; unit i kappa^2 H^2/(8pi^2)
third69 = 3*(L*md02 - 2*d0)
print('  B (69) delta term, inner delta only, unit i kappa^2 H^2/(8 pi^2):', [sp.expand(c) for c in third69],
      '   printed B (69):', [3*L, 6*L, -3*L, -6*L])
