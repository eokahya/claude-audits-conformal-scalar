"""check_K2g_late_time.py -- K2 part (c): what the local ln(aa') terms do physically, and the late-time content.

Post-audit comparison, written after the audit at the author's request. GMPW was not used during the audit;
see README.md in this folder and ../README.md for the provenance and the timeline.

Purpose
    (i) Act with every term of GMPW (115) on the tree mode g = exp(-i k eta + i k.x) of the rescaled field, with
        GMPW's explicit operator ordering, and classify the late-time response (secular or falling):
        - every nonlocal term of (115) has an x'-d'Alembertian outermost (explicitly, or because d^2 = d'^2 on
          functions of x - x'), so it annihilates the tree mode (up to initial-surface terms);
        - the local ln(aa') terms give only falling (non-secular) responses: d^2 d'^2 -> 0, d.d' -> O(k a),
          grad.grad' -> O(k^2 ln a);
        - only the H^4 a^2 term (delta_fin) is secular.
    (ii) Diagram by diagram, GMPW's finite H^4 a^2 terms give the secular coefficients of the primitive; compare with
        the audit's decomposition (docs/12, 'What is physical'; G12a): 4-point 2, kinetic 0, cross -5/3, CC-CC 1/3.
    (iii) Bare-parameter identification kappa^2 c3 = -delta (check_K2a, exact in D, no pole): GMPW's late-time
        mode equals the audit's corrected one for every value of the free counterterm.
    This is a consequence of the K2 result (same distribution modulo counterterms), not a separate input.

Conventions
    Rescaled-frame mode equation (audit T29, C (26) with the derived operator; GMPW (116)):
        d^2 u~ - int d^4x' M~^2 u~' = 0,  M~^2 = i (-i M~^2);  first order: (d_eta^2 + k^2) u~1 = -int M~^2 u~0'.
    Write u~1 = F(eta) u~0; then F'' - 2 i k F' = s(eta) with s = source/u~0, and with data F = F' = 0 at eta_i,
        F(eta) = int_{eta_i}^{eta} s(tau) (exp(2ik(eta - tau)) - 1)/(2ik) d tau   (exact).
    Units H = 1 in the numerics, eta_i = -1 (a(eta_i) = 1).

Expected result
    nonlocal terms annihilate g; local responses as listed; numerical growth coefficients per unit ln a: 1 for
    s = 1/eta^2 (the H^4 a^2 structure), ~0 for s = i k/eta and s = k^2 ln(-eta); per-diagram coefficients
    (2, 0, -5/3, 1/3), total 2/3 = the audit's; u~ -> u~0 [1 - kappa^2 H^2 delta_fin ln a] = audit's
    u~0 [1 + kappa^2 H^2 (c3 + 1/(24 pi^2)) ln a] with c3 = -1/(24 pi^2) - delta_fin.
    Ends with 'K2g: ALL CHECKS PASSED'.  Runtime ~30 s.
"""
import sympy as sp
import mpmath as mp

ok_all = True


def check(label, cond):
    global ok_all
    print(('  [ok]   ' if cond else '  [FAIL] ') + label)
    ok_all = ok_all and bool(cond)


R = sp.Rational
pi = sp.pi
H = sp.Symbol('H', positive=True)
k = sp.Symbol('k', positive=True)
eta, etap = sp.symbols('eta etap', negative=True)
x1, x1p = sp.symbols('x1 x1p', real=True)
kap2 = sp.Symbol('kappa2', positive=True)
a = -1/(H*eta)
g = sp.exp(-sp.I*k*eta + sp.I*k*x1)
gp = sp.exp(-sp.I*k*etap + sp.I*k*x1p)
d2 = lambda G: -sp.diff(G, eta, 2) + sp.diff(G, x1, 2)
d2p = lambda G: -sp.diff(G, etap, 2) + sp.diff(G, x1p, 2)

print('K2g. Late-time content of GMPW (115) and comparison with the audit')
print()
print('(i) Nonlocal terms of (115) on the tree mode')
check('d\'^2 g\' = 0 (massless, conformally coupled tree mode)', sp.simplify(d2p(gp)) == 0)
Fd = sp.Function('Phi')
diff_fn = Fd(eta - etap, x1 - x1p)
check('d^2 Phi(x - x\') = d\'^2 Phi(x - x\') for any function of the difference',
      sp.simplify((d2(diff_fn) - d2p(diff_fn)).doit()) == 0)
print('   T1 = d^2 d\'^2 {(1/aa\') d^2[..]}: d\'^2 outermost.  T2 = (19 d^2 - 18 Lap) d^2[..] and T3 = Lap d^2[..] act on')
print('   functions of x - x\', so one d^2 can be written as d\'^2 outermost.  Integrating d\'^2 by parts onto u~0 gives')
print('   zero (up to terms on the initial surface, which change only the homogeneous constant C(k), as in the audit).')
print('   The same holds for the Schwinger-Keldysh +- kernels (GMPW (117)-(119)): the operators stay outside.')
print()

print('(ii) Local terms of (115) on the tree mode, with GMPW\'s ordering (derivatives outside the product)')
la = sp.log(a)
wa = sp.Symbol('alpha_fin')
wb = sp.Symbol('beta_fin')
wg = sp.Symbol('gamma_fin')
wd = sp.Symbol('delta_fin')
w_alpha = 2*la/(96*pi**2) - wa                 # coincidence value w(x,x) of the alpha weight
w_beta = 19*2*la/(96*pi**2) + wb
w_gamma = 5*2*la/(16*pi**2) + wg
# int d^4x' d^2 d'^2 [w delta/(aa')] g' = d^2 [w(x,x) a^-2 d^2 g]
act_alpha = d2(w_alpha*a**-2*d2(g))
# int d^4x' d.d'[w delta] g' = -d_mu [w(x,x) d^mu g]  (spacelike signature: d_mu w d^mu g = -d_0 w d_0 g + ...)
act_beta = -(w_beta*d2(g) - sp.diff(w_beta, eta)*sp.diff(g, eta))
# int d^4x' grad.grad'[w delta] g' = -grad.[w(x,x) grad g] = -w(x,x) Lap g
act_gamma = -w_gamma*sp.diff(g, x1, 2)
# M~^2 = i (-i M~^2):  alpha: +kappa^2 d^2d'^2{w i delta/aa'} -> M~^2 = -kappa^2 (..);  beta: +kappa^2 H^2 d.d'{w i delta}
# -> M~^2 = -kappa^2 H^2 (..);  gamma: -kappa^2 H^2 grad.grad'{w i delta} -> M~^2 = +kappa^2 H^2 (..);
# delta: -delta_fin kappa^2 H^4 a^2 i delta -> M~^2 = +delta_fin kappa^2 H^4 a^2 delta
src = {'alpha (d^2 d\'^2, incl. ln(aa\'))': sp.simplify(-(-kap2*act_alpha)/g),
       'beta  (H^2 d.d\', incl. 19 ln(aa\')/96pi^2)': sp.simplify(-(-kap2*H**2*act_beta)/g),
       'gamma (H^2 grad.grad\', incl. -5 ln(aa\')/16pi^2)': sp.simplify(-(kap2*H**2*act_gamma)/g),
       'delta_fin (H^4 a^2)': sp.simplify(-(wd*kap2*H**4*a**2*g)/g)}
A_ = sp.Symbol('a', positive=True)
for lab, sv in src.items():
    pretty = sp.simplify(sp.expand_log(sp.simplify(sv).subs(eta, -1/(H*A_)), force=True))
    print('   %-46s source s = %s' % (lab, sp.collect(sp.expand(pretty), sp.log(A_))))
check('alpha structure (with its ln(aa\')) gives no source on the tree mode', src['alpha (d^2 d\'^2, incl. ln(aa\'))'] == 0)
sb = sp.simplify(src['beta  (H^2 d.d\', incl. 19 ln(aa\')/96pi^2)'])
check('beta structure: beta_fin drops out; the ln(aa\') part leaves s = i k kappa^2 H^2 (38/96 pi^2)/eta = O(k a)',
      sp.simplify(sb - sp.I*k*kap2*H**2*R(38, 96)/(pi**2*eta)) == 0)
sg = sp.simplify(src['gamma (H^2 grad.grad\', incl. -5 ln(aa\')/16pi^2)'])
check('gamma structure: source proportional to k^2 (ln a and gamma_fin)', sp.simplify(sg.subs(k, 0)) == 0)
print()

print('    late-time growth per unit ln a of F\'\' - 2ikF\' = s, F = F\' = 0 at eta = -1 (H = 1, k = 1, numerics):')
mp.mp.dps = 30
kk = mp.mpf(1)


def Fsol(s, et):
    integrand = lambda t: s(t)*(mp.exp(2j*kk*(et - t)) - 1)/(2j*kk)
    pts = [-1] + [-mp.mpf(10)**(-j) for j in range(1, int(-mp.log10(-et)) + 1)] + [et]
    pts = sorted(set(pts))
    return mp.quad(integrand, pts)


tests = {'s = 1/eta^2      (H^4 a^2)': lambda t: 1/t**2,
         's = i k/eta      (beta ln term)': lambda t: 1j*kk/t,
         's = k^2 ln(-eta) (gamma ln term)': lambda t: kk**2*mp.log(-t)}
rates = {}
for lab, s in tests.items():
    vals = [Fsol(s, -mp.mpf(10)**(-n)) for n in (6, 7, 8)]
    r1 = (vals[1] - vals[0])/mp.log(10)
    r2 = (vals[2] - vals[1])/mp.log(10)
    rates[lab] = (r1, r2)
    print('      %-34s dF/d ln a: %s, %s' % (lab, mp.nstr(r1, 8), mp.nstr(r2, 8)))
r_sec = rates['s = 1/eta^2      (H^4 a^2)']
check('H^4 a^2 source: growth coefficient 1 per unit ln a (secular, a mass shift)',
      abs(r_sec[1] - 1) < mp.mpf('1e-4'))
check('beta and gamma ln(aa\') sources: growth coefficient -> 0 (falling, non-secular)',
      all(abs(rates[l][1]) < mp.mpf('1e-4') for l in rates if 'H^4' not in l))
print()

print('(iii) Secular coefficients by diagram (GMPW finite H^4 a^2 terms; units kappa^2 H^2/(16 pi^2) per ln a)')
# -i M~^2 = +i kappa^2 c S3 delta^4 gives u~1 -> +kappa^2 H^2 c ln a u~0 (coefficient 1, see the numerics above)
gm = {'4-point (43)+(46)': R(1, 4) - R(1, 8), 'kinetic (41)+(60)': 0,
      'cross ab+ba (81)': R(1, 24)*R(-5, 2), 'CC-CC bb (98)': R(1, 32)*R(2, 3)}   # units kappa^2 H^4 a^2/pi^2
audit = {'4-point (43)+(46)': 2, 'kinetic (41)+(60)': 0, 'cross ab+ba (81)': R(-5, 3), 'CC-CC bb (98)': R(1, 3)}
tot = 0
for lab, v in gm.items():
    val = v*16                              # (c/pi^2) -> 16 pi^2 c/pi^2 ... per unit kappa^2 H^2/(16 pi^2)
    tot += val
    print('   %-22s GMPW %-6s audit (docs/12, G12a) %s' % (lab, val, audit[lab]))
    check('%s agrees' % lab, val == audit[lab])
print('   total at zero bare H^4 a^2 counterterm: GMPW %s, audit 2/3' % tot)
check('total 2/3 (the value the audit could not re-derive independently for the cross and CC-CC parts)', tot == R(2, 3))
print()

print('(iv) Bare-parameter identification and the late-time mode')
c3, dfin = sp.symbols('c3 delta_fin')
delta_bare = kap2*(1/(24*pi**2) + dfin)        # GMPW (114) in the (115) normalization (check_K2c part G)
c3_of_delta = -delta_bare/kap2                 # kappa^2 c3 = -delta (check_K2a part E)
gmpw_coef = -kap2*H**2*dfin                    # from the delta_fin source above (coefficient 1 per unit)
audit_coef = kap2*H**2*(c3 + 1/(24*pi**2))     # docs/12 'Result in both frames': (kappa^2 H^2/(16 pi^2)) (16 pi^2 c3 + 2/3)
check('GMPW (115): u~ -> u~0 [1 - kappa^2 H^2 delta_fin ln a]  equals the audit\'s u~0 [1 + kappa^2 H^2 (c3 + 1/24pi^2) ln a]',
      sp.simplify(audit_coef.subs(c3, c3_of_delta) - gmpw_coef) == 0)
print('   with c3 = -delta/kappa^2 = %s.' % sp.simplify(c3_of_delta))
print('   GMPW\'s delta_fin = 0 is the audit\'s no-induced-mass condition c3 = -1/(24 pi^2); the minimal choice c3 = 0 is')
print('   delta_fin = -1/(24 pi^2) and gives the enhancement (2/3) kappa^2 H^2/(16 pi^2) ln a.  The local ln(aa\') terms')
print('   of (115) play no role in this.')
print()
print('K2g: ALL CHECKS PASSED' if ok_all else 'K2g: SOME CHECKS FAILED')
