"""check_R1_independent.py -- referee re-check of the post-audit comparison with Glavan et al. (2020), Eq. (115).

Provenance
    Written on 20 October 2026 by the referee of the post-audit comparison, after the scripts of K1-K3, E and W and docs
    page 14 were written.  Post-audit material: Glavan, Miao, Prokopec and Woodard (GMPW), Phys. Rev. D 101, 106016
    (2020), arXiv:2003.02549, was not used during the audit.  This script shares no code with K1-K3, E or W and imports
    nothing from the audit's folders.  Every GMPW number below was transcribed again by the referee from 200 and 400 dpi
    renders of arXiv:2003.02549v2 (equation numbers as printed): (41), (43), (46) [4-point], (60) [aa], (61) [A0, A1],
    (81) [ab+ba], (98) [bb], (99) [primitive], (101) [flat limit], (106)-(110) [counterterm vertices], (111)-(114)
    [counterterm values], (115) [renormalized].  Audit numbers are quoted from the canonical findings list (docs page 12)
    next to where they are used.

Purpose (each part re-derives one claim of docs page 14 by a route different from the comparison scripts)
    A  The nonlocal part of (115) at x != x': radial calculus with genuine logarithms (sympy), term by term, against
       the audit's corrected kernel T27 (5); GMPW's diagrams (60) and (81) against the audit's kinetic and cross shares.
    B  The counterterm dictionary, re-derived by integrating P1 = (1/2) a^2 (Box phi~)^2 by parts on de Sitter, and
       the pole residues of (111)-(114) mapped to the audit's d1..d6.
    C  The three local ln(aa') coefficients of (115) from the poles of (99), by the rule pole x [(aa')^((4-D)/2) - 1].
    D  The finite H^4 a^2 iδ^4 terms of GMPW, diagram by diagram, against the audit's 2 + 0 - 5/3 + 1/3 = 2/3.
    E  The local terms of (115) acting on the tree mode (x'-integration by parts, sympy): sources at orders (k/a)^0,
       (k/a)^1, (k/a)^2 ln a, and the late-time coefficient of ln a for the corrected and the printed operator.
    F  The Paper C rows of the late-time table of docs page 14: unit conversion of C (56), the corrected-operator
       particular solutions from the step Totals, the u_CC coefficients and the breakdown e-folds for GH^2 = 1e-10.

Expected output
    expected_output/check_R1_independent.txt; ends with "R1: ALL CHECKS PASSED".  Runtime about 3 s (sympy, mpmath).
"""
import sys
import time
import sympy as sp
import mpmath as mp

sys.stdout.reconfigure(line_buffering=True)

t0 = time.time()
FAILS = []


def check(label, ok):
    print(f'  [{"ok" if ok else "FAIL"}]   {label}')
    if not ok:
        FAILS.append(label)


R = sp.Rational
print('R1. Referee re-check of the post-audit comparison with GMPW (2020) Eq. (115); no code shared with K1-K3, E, W\n')

# ================================================================================================ A. nonlocal part
print('A. Nonlocal part of (115) at x != x\' (radial calculus, genuine logarithms; units kappa^2/pi^4)')
eta, etap = sp.symbols('eta etap', negative=True)
r, H, mu = sp.symbols('r H mu', positive=True)
s = r**2 - (eta - etap)**2                       # Delta x^2; spacelike region s > 0, so the logs are real


def lap(F):                                      # spatial Laplacian on x (or x') of a function of r = |x - x'|
    return sp.diff(F, r, 2) + 2*sp.diff(F, r)/r


def box(F):                                      # d^2 = -d_eta^2 + Lap  (on x)
    return -sp.diff(F, eta, 2) + lap(F)


def boxp(F):                                     # d'^2 = -d_eta'^2 + Lap'  (on x')
    return -sp.diff(F, etap, 2) + lap(F)


def logfree(expr):
    """replace every log atom by a symbol, cancel; return (expression, the log symbols that survive)"""
    logs = sorted(expr.atoms(sp.log), key=sp.srepr)
    Ls = sp.symbols(f'L0:{len(logs)}') if logs else ()
    e = sp.factor(sp.cancel(sp.together(expr.subs(dict(zip(logs, Ls))))))
    return e, [L for L in Ls if e.has(L)]


f_mu = sp.log(mu**2*s)/s
f_H = (sp.log(H**2*s/4)/2 + 1)/s
inv_aap = H**2*eta*etap                          # 1/(aa') with a = -1/(H eta)
g_mu, left1 = logfree(box(f_mu))                 # d^2 [ln(mu^2 Dx^2)/Dx^2]
g_H, left2 = logfree(box(f_H))                   # d^2 [(ln(H^2 Dx^2/4)/2 + 1)/Dx^2]
check(f'd^2[ln(mu^2Dx^2)/Dx^2] = {sp.factor(g_mu*s**2)}/Dx^4 and d^2[(ln(H^2Dx^2/4)/2 + 1)/Dx^2] = '
      f'{sp.factor(g_H*s**2)}/Dx^4 at x != x\': no logarithm, no mu, no ln(H^2/4), no "+1" survives',
      not left1 and not left2 and sp.simplify(g_mu*s**2 + 4) == 0 and sp.simplify(g_H*s**2 + 2) == 0)
T1 = R(1, 384)*box(boxp(inv_aap*g_mu))           # 1/(aa') inside the outer d^2 d'^2, as printed
T2 = -H**2/384*(19*box(g_mu) - 18*lap(g_mu))
T3 = H**2/16*lap(g_H)                            # d^2 Lap = Lap d^2 on functions of x - x'
B1, B2, B3 = H**2/s**3, H**2*eta*etap/s**4, H**2*(eta - etap)**2/s**4   # H^2/Dx^6, 1/(aa' Dx^8), H^2 Deta^2/Dx^8


def on_basis(expr):
    e, left = logfree(expr)
    if left:
        return None
    c1_, c2_, c3_ = sp.symbols('c1 c2 c3')
    num, _ = sp.fraction(sp.cancel(sp.together(e - (c1_*B1 + c2_*B2 + c3_*B3))))
    sol = sp.solve(sp.Poly(sp.expand(num), r, eta, etap).coeffs(), [c1_, c2_, c3_], dict=True)
    return (sol[0][c1_], sol[0][c2_], sol[0][c3_]) if sol else None


vec = {}
for name, T, expect in (('(115) term 1  d^2d\'^2((1/aa\')d^2[ln(mu^2Dx^2)/Dx^2])/384', T1, (R(1, 6), -2, 0)),
                        ('(115) term 2  -H^2(19d^4-18Lap d^2)[ln(mu^2Dx^2)/Dx^2]/384', T2, (R(-2, 3), 0, R(-9, 2))),
                        ('(115) term 3  H^2 d^2 Lap[(ln(H^2Dx^2/4)/2+1)/Dx^2]/16', T3, (R(-3, 2), 0, -3))):
    v = on_basis(T)
    vec[name] = v
    print(f'   {name:62s} -> (B1, B2, B3) = {v}')
    check(f'{" ".join(name.split()[:3])}: coefficients {expect} as in docs page 14', v == expect)
tot = tuple(sum(v[i] for v in vec.values()) for i in range(3))
audit = (-2, -2, R(-15, 2))                      # T27 (5): -(2 kappa^2/pi^4)[H^2/Dx^6 + 1/(aa'Dx^8) + (15/4) H^2Deta^2/Dx^8]
print(f'   sum of the three terms: {tot};  audit T27 (5): {audit}')
check('nonlocal part of (115) = T27 (5) identically in eta, eta\', r, H, mu', tot == audit)
v_out = on_basis(R(1, 384)*inv_aap*box(boxp(g_mu)))   # misreading: 1/(aa') outside the outer d^2 d'^2
shift = tuple(p_ - q_ for p_, q_ in zip(v_out, vec[list(vec)[0]]))
check(f'1/(aa\') read outside changes term 1 by {shift} = -kappa^2 H^2/(6 pi^4 Dx^6)', shift == (R(-1, 6), 0, 0))
# diagrams (60) and (81), nonlocal lines as printed (PDF pp. 12 and 16)
aa = H**2/16*lap(g_H) - 3*H**2/128*(3*box(g_mu) - 2*lap(g_mu))
abba = H**2/96*(box(boxp(inv_aap*g_mu))/(4*H**2) + 2*box(g_mu))
v_aa, v_ab = on_basis(aa), on_basis(abba)
print(f'   (60) aa nonlocal: {v_aa};  (81) ab+ba nonlocal: {v_ab}')
check('(60) = audit kinetic share -(kappa^2H^2/(4pi)^4)[384/Dx^6 + 1920 Deta^2/Dx^8] = (-3/2, 0, -15/2)',
      v_aa == (R(-3, 2), 0, R(-15, 2)))
check('(81) = audit cross share -(kappa^2/(2pi^4))[H^2/Dx^6 + 4/(aa\'Dx^8)] = (-1/2, -2, 0)', v_ab == (R(-1, 2), -2, 0))
check('(60) + (81) = nonlocal part of (115) (and (98) has no nonlocal part)',
      tuple(p_ + q_ for p_, q_ in zip(v_aa, v_ab)) == tot)
w_aa = sp.Symbol('w')                            # w = 1/(aa'); the flat limit is H -> 0 with a, a' -> 1
flat = sp.limit((tot[0]*H**2/s**3 + tot[1]*w_aa/s**4 + tot[2]*H**2*(eta - etap)**2/s**4).subs(w_aa, 1), H, 0)
check('H -> 0 (a, a\' -> 1): -2/Dx^8, the nonlocal term of (101): kappa^2 d^6[ln(mu^2Dx^2)/Dx^2]/(384 pi^4)',
      sp.simplify(flat + 2/s**4) == 0 and sp.simplify(R(1, 384)*box(box(g_mu)) + 2/s**4) == 0)

# ================================================================================================ B. dictionary, poles
print('\nB. Counterterm dictionary (re-derived) and pole residues of (111)-(114) in the audit basis')
# Re-derivation, f = phi~(eta, x), ' = d_eta, a' = H a^2, Box f = a^-2 [d^2 f - (D-2) H a f']:
#   P1 = (1/2) a^2 (Box f)^2 = (1/2) a^-2 (d^2 f)^2 - (D-2) H a^-1 f' d^2 f + (1/2)(D-2)^2 H^2 f'^2,
#   a^-1 f' f''        = t.d. + (1/2) H f'^2         (since (a^-1)' = -H),
#   a^-1 f' Lap f      = t.d. - (1/2) H (d_i f)^2,
#   => P1 = J1 + (1/2)(D-1)(D-2) H^2 f'^2 + (1/2)(D-2) H^2 (d_i f)^2 + t.d.,   J1 = (1/2) a^-2 (d^2 f)^2.
# With P2 = (1/2) H^2 f d^2 f = (1/2) H^2 [f'^2 - (d_i f)^2] + t.d. and P4 = -(1/2) H^2 (d_i f)^2:
#   P1 = J1 + (D-1)(D-2) P2 - D(D-2) P4 + t.d.   (checked below on the coefficients of H^2 f'^2 and H^2 (d_i f)^2).
D = sp.Symbol('D')
fp2, fi2 = sp.symbols('fp2 fi2')                 # stand for H^2 f'^2 and H^2 (d_i f)^2 after integration by parts
P1_rest = R(1, 2)*(D - 2)**2*fp2 + (D - 2)*(R(1, 2)*fp2 + R(1, 2)*fi2)   # the two cross terms, reduced as above
P2_, P4_ = R(1, 2)*(fp2 - fi2), -R(1, 2)*fi2
check('P1 - J1 = (D-1)(D-2) P2 - D(D-2) P4 up to total derivatives',
      sp.expand(P1_rest - ((D - 1)*(D - 2)*P2_ - D*(D - 2)*P4_)) == 0)
# GMPW (106): Delta L = -alpha J1 - beta P2 + gamma P4 - delta P3 (P3 = (1/2) H^4 a^2 f^2);
# audit: Delta L = kappa^2 (c1 P1 + c2 P2 + c3 P3 + c4 P4)  =>  the dictionary of docs page 14 (K2a):
k2 = sp.Symbol('kappa2', positive=True)
alpha, beta, gamma, delta = sp.symbols('alpha beta gamma delta')
c1 = -alpha/k2
c2 = -beta/k2 - (D - 1)*(D - 2)*c1
c3 = -delta/k2
c4 = gamma/k2 + D*(D - 2)*c1
check('kappa^2 c1 = -alpha, kappa^2[c2 + (D-1)(D-2)c1] = -beta, kappa^2 c3 = -delta, kappa^2[c4 - D(D-2)c1] = gamma',
      all(sp.simplify(e) == 0 for e in (k2*c1 + alpha, k2*(c2 + (D - 1)*(D - 2)*c1) + beta, k2*c3 + delta,
                                         k2*(c4 - D*(D - 2)*c1) - gamma)))
# GMPW (61): A0 = H^(D-2) Gamma(D-1)/((4pi)^(D/2) Gamma(D/2)) pi cot(pi D/2), A1 = mu^(D-4) H^2 Gamma(D/2)/(4 pi^(D/2)(D-4)).
# Only residues matter here.  In units K = H^(D-4)/(4pi)^(D/2) both have residue 4 H^2 (checked numerically at
# D = 4 + 1e-25 with 80 digits, so that pi D/2 keeps the 1e-25 part to many digits):
mp.mp.dps = 80
Hn, mun, epsn = mp.mpf('1.3'), mp.mpf('0.7'), mp.mpf('1e-25')
Dn = 4 + epsn
Kn = Hn**(Dn - 4)/(4*mp.pi)**(Dn/2)
A0n = Hn**(Dn - 2)/(4*mp.pi)**(Dn/2)*mp.gamma(Dn - 1)/mp.gamma(Dn/2)*mp.pi*mp.cot(mp.pi*Dn/2)
A1n = mun**(Dn - 4)*Hn**2/(4*mp.pi**(Dn/2))*mp.gamma(Dn/2)/(Dn - 4)
check('(D-4) A0/K -> 4 H^2 and (D-4) A1/K -> 4 H^2 at D -> 4 (GMPW (100): both limits H^2/(4 pi^2))',
      abs(epsn*A0n/Kn/(4*Hn**2) - 1) < 1e-20 and abs(epsn*A1n/Kn/(4*Hn**2) - 1) < 1e-20)
K = sp.Symbol('K', positive=True)
A0 = 4*H**2*K/(D - 4)                            # pole parts only
A1 = 4*H**2*K/(D - 4)
poles = {alpha: -k2*A1/(4*(D - 1)*(D - 3)*H**2), beta: 19*k2*A1/(12*H**2), gamma: k2/H**2*(A0 + R(3, 2)*A1),
         delta: 0}                               # GMPW (111)-(114), divergent parts
cvals = {n: e.subs(poles) for n, e in (('c1', c1), ('c2', c2), ('c3', c3), ('c4', c4))}
# divergent parts: c1 = -d1, c2 = -d2 + (D-2) d1, c3 = -d3, c4 = -d4 (+ finite Delta c_i)
d1 = -cvals['c1']
d2 = -cvals['c2'] + (D - 2)*d1
d3 = -cvals['c3']
d4 = -cvals['c4']
d5 = 2*(D - 2)*d1                                # x <-> x' symmetry identities (findings S2)
d6 = (D - 2)*(d2 - (D - 2)*d1)
res = [sp.nsimplify(sp.limit(sp.simplify(d*(D - 4)/K), D, 4)) for d in (d1, d2, d3, d4, d5, d6)]
print(f'   residues of d1..d6 from GMPW (111)-(114), units K/(D-4): {res}')
check('= the audit\'s corrected residues (-1/3, 23/3, 0, -38/3, -4/3, 50/3) (findings 8.1, T27)',
      res == [R(-1, 3), R(23, 3), 0, R(-38, 3), R(-4, 3), R(50, 3)])
print('   (d5 and d6 follow from d1 and d2 by x <-> x\' symmetry, so four independent residues are compared.)')

# ================================================================================================ C. local ln(aa')
print('\nC. Local ln(aa\') coefficients of (115) from the poles of (99)')
P = sp.Symbol('P', positive=True)               # P = aa'
K4 = 1/(16*sp.pi**2)                             # K at D = 4
# (99) poles: -kappa^2 A1/(4(D-1)(D-3)H^2) d^2d'^2[i delta^D/(aa')^(D/2-1)], -(19/12) kappa^2 A1 d.d'[../(aa')^(D/2-2)],
#             +kappa^2 (A0 + 3A1/2) grad.grad'[../(aa')^(D/2-2)];  (aa')^-(D/2-1) = (aa')^-1 (aa')^((4-D)/2).
# A pole R/(D-4) times [(aa')^((4-D)/2) - 1] -> -(R/2) ln(aa') + O(D-4): only the residue at D = 4 enters.
for name, coef, printed in (('alpha: d^2d\'^2[ln(aa\') i delta/(aa\')]', -k2*A1/(4*(D - 1)*(D - 3)*H**2),
                             k2/(96*sp.pi**2)),
                            ('beta : H^2 d.d\'[ln(aa\') i delta]', -R(19, 12)*k2*A1/H**2, 19*k2/(96*sp.pi**2)),
                            ('gamma: H^2 grad.grad\'[ln(aa\') i delta]', k2*(A0 + R(3, 2)*A1)/H**2,
                             -5*k2/(16*sp.pi**2))):
    Rres = sp.limit(sp.simplify(coef*(D - 4)), D, 4).subs(K, K4)
    eps_ = sp.Symbol('epsilon')
    remainder = sp.series(Rres/eps_*(P**(-eps_/2) - 1), eps_, 0, 1).removeO()
    lncoef = sp.simplify(sp.diff(remainder, P)*P)
    print(f'   {name:40s} remainder coefficient of ln(aa\'): {lncoef}   (115) prints {printed}')
    check(f'{name.split(":")[0].strip()}: pole x [(aa\')^((4-D)/2) - 1] -> -(1/2) Res ln(aa\') = the coefficient of (115)',
          sp.simplify(lncoef - printed) == 0)
gres = sp.limit(sp.simplify(k2*(A0 + R(3, 2)*A1)/H**2*(D - 4)), D, 4).subs(K, K4)
check('gamma: split -5/(16pi^2) = -2/(16pi^2) [A0] - 3/(16pi^2) [A1]',
      sp.simplify(-sp.limit(sp.simplify(k2*A0/H**2*(D - 4)), D, 4).subs(K, K4)/2 + 2*k2/(16*sp.pi**2)) == 0
      and sp.simplify(-gres/2 + 5*k2/(16*sp.pi**2)) == 0)

# ================================================================================================ D. H^4 a^2 terms
print('\nD. Finite H^4 a^2 i delta^4 terms of GMPW by diagram (units kappa^2 H^2/(16 pi^2), i.e. x 16 pi^2/kappa^2 H^4)')
u = 16*sp.pi**2
diag = {'4-point (43) + (46)': u*(1/(4*sp.pi**2) - 1/(8*sp.pi**2)),
        'kinetic (41) + (60)': 0,                # (41): only d.d' and grad.grad' A0 terms; (60): no H^2 a^2 term
        'cross (81)': u*(R(-5, 2)/(24*sp.pi**2)),
        'CC-CC (98)': u*(R(2, 3)/(32*sp.pi**2))}
audit_split = {'4-point (43) + (46)': 2, 'kinetic (41) + (60)': 0, 'cross (81)': R(-5, 3), 'CC-CC (98)': R(1, 3)}
for k_, v in diag.items():
    v = sp.nsimplify(sp.simplify(v))
    print(f'   {k_:22s} GMPW {str(v):6s} audit (findings 8.4) {audit_split[k_]}')
    check(f'{k_}: equal', v == audit_split[k_])
total99 = sp.nsimplify(sp.simplify(u*R(1, 2)/(12*sp.pi**2)))
check(f'(99) total (kappa^2H^2/(12pi^2))(1/2)H^2a^2 gives {total99} = sum of the diagrams = 2/3',
      total99 == R(2, 3) == sum(audit_split.values()))
check('(114): delta = 0 + kappa^2/(24 pi^2) + delta_fin cancels exactly this finite term (kappa^2/(24 pi^2) x 16 pi^2/'
      'kappa^2 = 2/3)', sp.nsimplify(u/(24*sp.pi**2)) == R(2, 3))

# ================================================================================================ E. tree mode
print('\nE. Local terms of (115) on the tree mode g = exp(-ik eta + ik.x)  (H = 1, a = -1/eta; Sigma per kappa^2 u~0/(16pi^2))')
# Source of (d_eta^2 + k^2) u~1 = Sigma:  Sigma e^{ik.x} = -int d^4x' M~^2 g,  M~^2 = -c O{w delta^4} for a term
# c O{w i delta^4} of -i M~^2.  Integrating the x'-derivatives by parts:
#   d.d'{w delta}:         int ... g = -d_mu[W d^mu g],   W(eta) = w(eta, eta)
#   grad.grad'{w delta}:   int ... g = -W Lap g
#   d^2 d'^2{w delta/aa'}: int ... g = d^2[(W/a^2) d^2 g] = 0, since d^2 g = 0
k = sp.Symbol('k', positive=True)
et = sp.Symbol('eta', negative=True)
g = sp.exp(-sp.I*k*et)                           # spatial factor: Lap -> -k^2
a_ = -1/et
lnaa = 2*sp.log(a_)                              # ln(aa') at eta' = eta
dsq = lambda F: -sp.diff(F, et, 2) - k**2*F      # d^2 on F(eta) e^{ik.x}
check('tree mode is massless: d^2 g = 0', sp.simplify(dsq(g)) == 0)


def dd(W):                                       # int d.d'{W delta} g = -d_mu(W d^mu g),  d^mu = (-d_eta, grad)
    return -(-sp.diff(W*sp.diff(g, et), et) + W*(-k**2)*g)


def gg(W):                                       # int grad.grad'{W delta} g = -W Lap g
    return -W*(-k**2)*g


gh, dh = sp.symbols('gammahat deltahat')        # 16 pi^2 gamma_fin, 16 pi^2 delta_fin
# c values in units kappa^2/(16 pi^2) (H = 1):
src = {'beta ln(aa\')': R(19, 96)*16*dd(lnaa), 'beta_fin (per unit 16pi^2 beta_fin)': dd(sp.Integer(1)),
       'gamma ln(aa\')': -R(5, 16)*16*gg(lnaa), 'gamma_fin': -gh*gg(sp.Integer(1)), 'delta_fin': -dh*a_**2*g}
Rhat = {n: sp.simplify(sp.expand(v/g)*et**2) for n, v in src.items()}   # R = eta^2 Sigma, per u~0, in x = k/a
x = sp.Symbol('x', positive=True)
for n, v in Rhat.items():
    vx = sp.simplify(v.subs(k, -x/et)).subs(sp.log(-1/et), sp.Symbol('lna'))
    print(f'   {n:36s} R-hat = {sp.simplify(vx)}')
lna = sp.Symbol('lna')
conv = lambda v: sp.expand(sp.simplify(v.subs(k, -x/et)).subs(sp.log(-1/et), lna))
check('beta ln(aa\') term: R-hat = -(19i/3) x  (counterterm independent, order k/a)',
      sp.simplify(conv(Rhat["beta ln(aa')"]) + sp.I*R(19, 3)*x) == 0)
check('beta_fin: R-hat = 0 (d^2 g = 0)', sp.simplify(Rhat['beta_fin (per unit 16pi^2 beta_fin)']) == 0)
check('gamma ln(aa\') term: R-hat = -10 x^2 ln a', sp.simplify(conv(Rhat["gamma ln(aa')"]) + 10*x**2*lna) == 0)
check('gamma_fin: R-hat = -gammahat x^2 (falling)', sp.simplify(conv(Rhat['gamma_fin']) + gh*x**2) == 0)
check('delta_fin: R-hat = -deltahat (the only non-falling source)', sp.simplify(Rhat['delta_fin'] + dh) == 0)
# late time: constant source S, (theta^2 + c theta) P = S with theta = d/d ln a: P = S ln a / c
th = sp.Symbol('N')
for cop, name in ((1, 'corrected operator d_t^2 + H d_t'), (3, 'printed operator d_t^2 + 3H d_t')):
    Pp = th/cop
    check(f'{name}: a constant source S gives u~1/u~0 -> S ln a/{cop}', sp.diff(Pp, th, 2) + cop*sp.diff(Pp, th) == 1)
S_nobare = -dh.subs(dh, 16*sp.pi**2*(-1/(24*sp.pi**2)))
check(f'no bare counterterm (delta = 0, delta_fin = -1/(24pi^2)): coefficient {sp.nsimplify(S_nobare)} = 2/3 = the audit '
      f'value at c3 = 0', sp.nsimplify(S_nobare) == R(2, 3))
c3s, dfs = sp.symbols('c3 delta_fin')
check('audit 16pi^2 c3 + 2/3 = GMPW -16pi^2 delta_fin  <=>  c3 = -delta_fin - 1/(24 pi^2)',
      sp.simplify((16*sp.pi**2*c3s + R(2, 3)).subs(c3s, -dfs - 1/(24*sp.pi**2)) + 16*sp.pi**2*dfs) == 0)

# ================================================================================================ F. Paper C rows
print('\nF. Paper C rows of the late-time table (units GH^2/pi = kappa^2 H^2/(4pi)^2)')
mp.mp.dps = 30
# (1a) C (56) printed: u~ ~ (1/sqrt(2k)){1 - (kappa^2H^2/pi^2)[-(3603/(2^9 15)) a ln a + (50033/(2^10 15)) a]}, C (44): -(Dc4 - 3/4) ln a
A_aln = 16*R(3603, 2**9*15)
A_a = -16*R(50033, 2**10*15)
check(f'(1a): (16 x 3603/(2^9 15), -16 x 50033/(2^10 15)) = ({A_aln}, {A_a}) = (1201/160, -50033/960)',
      (A_aln, A_a) == (R(1201, 160), R(-50033, 960)))
# (1b), (1c): RHS a[A ln a + B] (findings 8.3 / T32: printed Totals A = -1201/40, B = 42827/240; step Totals A = -1/40,
# B = 1729/80); corrected operator theta^2 + theta: particular solution a[p ln a + q], p = A/2, q = (B - 3p)/2
for lab, A, B, want in (('(1b)', R(-1201, 40), R(42827, 240), (R(-1201, 80), R(13409, 120))),
                        ('(1c)', R(-1, 40), R(1729, 80), (R(-1, 80), R(433, 40)))):
    p = A/2
    q = (B - 3*p)/2
    N_ = sp.Symbol('N')
    Pa = sp.exp(N_)*(p*N_ + q)
    ok = sp.simplify(sp.diff(Pa, N_, 2) + sp.diff(Pa, N_) - sp.exp(N_)*(A*N_ + B)) == 0
    check(f'{lab}: a[{A} ln a + {B}] -> a[{p} ln a + {q}] with the corrected operator', ok and (p, q) == want)
f1a = lambda N: mp.mpf(1201)/160*mp.e**N*N - mp.mpf(50033)/960*mp.e**N + mp.mpf(3)/4*N
f1b = lambda N: -mp.mpf(1201)/80*mp.e**N*N + mp.mpf(13409)/120*mp.e**N - 6*N**2 + mp.mpf(45)/4*N
f1c = lambda N: (-mp.mpf(1)/80*mp.e**N*N + mp.mpf(433)/40*mp.e**N + mp.mpf(4349)/240*N**3 - mp.mpf(36239)/480*N**2
                 + (mp.mpf(5399)/40 - 749*mp.pi**2/120)*N + mp.mpf(45)/4*N - 6*N**2)
scale = mp.mpf('1e-10')/mp.pi
for lab, f, Nstar, cl, ca in (('(1a)', f1a, '19.6', R(1201, 160), R(-50033, 960)),
                              ('(1b)', f1b, '19.0', R(-1201, 80), R(13409, 120)),
                              ('(1c)', f1c, '21.8', R(-1, 80), R(433, 40))):
    Nb = mp.findroot(lambda N: scale*abs(f(N)) - 1, 20)
    uln, ua = mp.mpf(cl.p)/cl.q/mp.pi, mp.mpf(ca.p)/ca.q/mp.pi
    print(f'   {lab}: |u~1/u~0| = 1 at N = {mp.nstr(Nb, 5)};  u_CC sqrt(2k) -> 1/a + GH^2({mp.nstr(uln, 4)} ln a + '
          f'{mp.nstr(ua, 5)})')
    check(f'{lab}: breakdown after {Nstar} e-folds for GH^2 = 1e-10, as tabulated', mp.nstr(Nb, 3) == Nstar)
tab = {'(1a)': ('2.389', '-16.59'), '(1b)': ('-4.779', '35.57'), '(1c)': ('-0.00398', '3.446')}
vals = {'(1a)': (R(1201, 160), R(-50033, 960)), '(1b)': (R(-1201, 80), R(13409, 120)), '(1c)': (R(-1, 80), R(433, 40))}
for lab, (sl, sa) in tab.items():
    cl, ca = vals[lab]
    check(f'{lab}: u_CC coefficients ({sl}, {sa}) = (coefficient/pi) rounded',
          (mp.nstr(mp.mpf(cl.p)/cl.q/mp.pi, len(sl.replace("-", "").replace(".", "").lstrip("0"))) == sl
           and mp.nstr(mp.mpf(ca.p)/ca.q/mp.pi, len(sa.replace("-", "").replace(".", "").lstrip("0"))) == sa))
check('(2), (3): -16 pi G H^2 delta_fin ln(a)/a and (GH^2/pi)(16pi^2 c3 + 2/3) ln(a)/a are kappa^2 H^2 x the relative '
      'coefficient (kappa^2 = 16 pi G)', sp.simplify(16*sp.pi*sp.Symbol('G') - 16*sp.pi**2*sp.Symbol('G')/sp.pi) == 0)

print()
if FAILS:
    print(f'R1: {len(FAILS)} CHECK(S) FAILED')
    for f_ in FAILS:
        print('   -', f_)
    print(f'[runtime {time.time() - t0:.0f} s]', file=sys.stderr)
    sys.exit(1)
print('R1: ALL CHECKS PASSED')
print(f'[runtime {time.time() - t0:.0f} s]', file=sys.stderr)
