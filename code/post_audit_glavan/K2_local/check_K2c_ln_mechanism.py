"""check_K2c_ln_mechanism.py -- K2 part (a): where GMPW's local ln(aa') terms come from.

Post-audit comparison, written after the audit at the author's request. GMPW was not used during the audit;
see README.md in this folder and ../README.md for the provenance and the timeline.

Purpose
    Show explicitly how a factor (aa')^{(4-D)/2} multiplying a 1/(D-4) pole produces the finite local ln(aa')
    terms of GMPW (115), that this factor sits in GMPW's primitive (99) and not in their counterterms (105),
    and compute both cross-renormalizations asked for in the task:
      * the audit's primitive renormalized with GMPW's counterterm Lagrangian (105)  -> no ln(aa');
      * GMPW's primitive (99) renormalized with the audit's counterterm Lagrangian      -> the same ln(aa') as (115).
    GMPW = Glavan, Miao, Prokopec, Woodard, PRD 101, 106016 (2020), arXiv:2003.02549.

Method
    A. Exact A0, A1 of GMPW (61); limits (100); series of A_i [(aa')^{(4-D)/2} - 1].
    B. (115)'s three ln(aa') coefficients from the poles of (99) (rebuilt in check_K2b), split into the A0 part
       (coincident propagator, GMPW (31)) and the A1 part (flat localization (56) at constant comoving mu).
    C. GMPW (31): i Delta_A(x;x) = -k_D [pi cot(pi D/2) - 2 ln a] equals -A0 a^{4-D} up to O(D-4).
    D. Audit primitive pole part i kappa^2 sum_j d_j S_j (constant d_j, exact-in-D structures, symmetry relations
       of T10/T27) plus GMPW counterterm vertices -i alpha V[J1] - i beta V[P2] + i gamma S4 - i delta S3:
       exact cancellation in D with alpha = kappa^2 d1, beta = kappa^2 [d2 + (D-2)^2 d1],
       gamma = kappa^2 [D(D-2) d1 - d4], delta = kappa^2 d3; the finite remainders map to the audit's Delta c_i.
    E. GMPW's pole terms R_i (aa')^{(4-D)/2} W_i plus either counterterm Lagrangian (vertices -R_i W_i, no a-power)
       leave -(1/2) Res_i ln(aa') W_i: the same in both cases.
    F. With a covariant (physical) scale mu^2 = mu^2_hat aa' the factor (aa')^{(4-D)/2} mu^{D-4} becomes a constant.
    G. Notation: the finite constants of (111)-(114) and of (115) differ by a factor kappa^2.

Expected result
    ln coefficients 1/(96 pi^2) [d^2 d'^2 (delta/aa')], 19/(96 pi^2) [H^2 d.d'], -5/(16 pi^2) [H^2 grad.grad']
    (= -2/(16 pi^2) from A0 and -3/(16 pi^2) from A1), 0 for H^4 a^2; D: identically zero remainder;
    E: identical remainders.  Ends with 'K2c: ALL CHECKS PASSED'.  Runtime ~10 s.
"""
import sympy as sp
from k2common import D, H, decompose, V_J1, V_P2

ok_all = True


def check(label, cond):
    global ok_all
    print(('  [ok]   ' if cond else '  [FAIL] ') + label)
    ok_all = ok_all and bool(cond)


R = sp.Rational
pi = sp.pi
eps = sp.Symbol('epsilon')                 # D = 4 + epsilon
mu = sp.Symbol('mu', positive=True)
P = sp.Symbol('P', positive=True)          # P = a a'
la = sp.Symbol('a', positive=True)
kap2 = sp.Symbol('kappa2', positive=True)

A0 = H**(D - 2)*sp.gamma(D - 1)/((4*pi)**(D/2)*sp.gamma(D/2))*pi*sp.cot(pi*D/2)        # GMPW (61)
A1 = mu**(D - 4)*H**2*sp.gamma(D/2)/(4*pi**(D/2)*(D - 4))                               # GMPW (61)

print('K2c. The ln(aa\') mechanism')
print()
print('A. Limits (100) and the expansion of a pole times (aa\')^{(4-D)/2}')
l0 = sp.limit(((D - 4)*A0).subs(D, 4 + eps), eps, 0)
l1 = sp.limit(((D - 4)*A1).subs(D, 4 + eps), eps, 0)
print('   lim (D-4) A0 = %s,  lim (D-4) A1 = %s' % (sp.simplify(l0), sp.simplify(l1)))
check('GMPW (100): both limits equal H^2/(4 pi^2)', sp.simplify(l0 - H**2/(4*pi**2)) == 0 and
      sp.simplify(l1 - H**2/(4*pi**2)) == 0)
for name, Ai in (('A0', A0), ('A1', A1)):
    expr = (Ai*(P**(-(D - 4)/2) - 1)).subs(D, 4 + eps)
    lim_ = sp.simplify(sp.limit(expr, eps, 0))
    print('   %s [(aa\')^{(4-D)/2} - 1] -> %s' % (name, lim_))
    check('%s [(aa\')^{(4-D)/2} - 1] -> -(H^2/(8 pi^2)) ln(aa\')' % name,
          sp.simplify(lim_ + H**2/(8*pi**2)*sp.log(P)) == 0)
print()

print('B. The ln(aa\') coefficients of (115) from the poles of (99)')
# (99): X0 = -kappa^2 A1/(4(D-1)(D-3)H^2) d^2 d'^2[i delta/(aa')^{D/2-1}],  (aa')^{1-D/2} = (aa')^-1 (aa')^{(4-D)/2}
#       X1 = -(19/12) kappa^2 A1 d.d'[i delta/(aa')^{D/2-2}],  X2 = kappa^2 (A0 + 3/2 A1) grad.grad'[...]
half_res = -H**2/(8*pi**2)                  # A_i [(aa')^{(4-D)/2} - 1] -> half_res ln(aa')
c_alpha = (-1/(4*3*1*H**2))*half_res        # coefficient of kappa^2 ln(aa') d^2 d'^2 [i delta/(aa')]
c_beta = (-R(19, 12))*half_res/H**2          # coefficient of kappa^2 H^2 ln(aa') d.d' [i delta]
c_gam_A0 = 1*half_res/H**2
c_gam_A1 = R(3, 2)*half_res/H**2             # coefficient of kappa^2 H^2 ln(aa') grad.grad' [i delta]
print('   d^2 d\'^2[ln(aa\') i delta/(aa\')]:  %s        (115): +1/(96 pi^2)' % sp.nsimplify(c_alpha))
print('   H^2 d.d\'[ln(aa\') i delta]:          %s     (115): +19/(96 pi^2)' % sp.nsimplify(c_beta))
print('   H^2 grad.grad\'[ln(aa\') i delta]:    %s = %s (A0) + %s (A1)     (115): -5/(16 pi^2)'
      % (sp.nsimplify(c_gam_A0 + c_gam_A1), sp.nsimplify(c_gam_A0), sp.nsimplify(c_gam_A1)))
print('   H^4 a^2 i delta:                    0  (no pole in delta)      (115): none')
check('alpha structure: 1/(96 pi^2)', sp.simplify(c_alpha - 1/(96*pi**2)) == 0)
check('beta structure: 19/(96 pi^2)', sp.simplify(c_beta - 19/(96*pi**2)) == 0)
check('gamma structure: -5/(16 pi^2) = -2/(16 pi^2) [A0] - 3/(16 pi^2) [A1]',
      sp.simplify(c_gam_A0 + c_gam_A1 + 5/(16*pi**2)) == 0 and sp.simplify(c_gam_A0 + 2/(16*pi**2)) == 0)
print('   Rule: every local ln(aa\') coefficient of (115) is exactly -(1/2) x (pole residue of the same structure).')
print()

print('C. The A0 part is the coincident A-propagator of GMPW (31): -k_D[pi cot(pi D/2) - 2 ln a] vs -A0 a^{4-D}')
kD = H**(D - 2)*sp.gamma(D - 1)/((4*pi)**(D/2)*sp.gamma(D/2))
diff = (-kD*(pi*sp.cot(pi*D/2) - 2*sp.log(la)) + A0*la**(4 - D)).subs(D, 4 + eps)
dlim = sp.simplify(sp.limit(diff, eps, 0))
print('   difference at D -> 4: %s' % dlim)
check('-A0 a^{4-D} reproduces the coincident propagator including its 2 k ln a (difference O(D-4))', dlim == 0)
print()

print('D. The audit primitive renormalized with GMPW\'s counterterm Lagrangian (105), exactly in D')
dJ1 = decompose(V_J1, structures=(1, 2, 3, 4, 5, 6))
dP2 = decompose(V_P2, structures=(1, 2, 3, 4, 5, 6))
d1, d2, d3, d4 = sp.symbols('d1 d2 d3 d4')
dd = {1: d1, 2: d2, 3: d3, 4: d4, 5: 2*(D - 2)*d1, 6: (D - 2)*(d2 - (D - 2)*d1)}   # T10/T27 symmetry relations
al = kap2*d1
be = kap2*(d2 + (D - 2)**2*d1)
ga = kap2*(D*(D - 2)*d1 - d4)
de = kap2*d3
rem = {j: sp.simplify(kap2*dd[j] + (-al*dJ1[j] - be*dP2[j] + (ga if j == 4 else 0) - (de if j == 3 else 0)))
       for j in range(1, 7)}
print('   primitive i kappa^2 sum d_j S_j  +  (-i alpha V[J1] - i beta V[P2] + i gamma S4 - i delta S3):')
print('   remainder per structure S1..S6 =', [rem[j] for j in range(1, 7)])
check('exact cancellation in D: no pole, no a-power, hence no ln(aa\') is generated', all(v == 0 for v in rem.values()))
print('   With the T27 residues (-1/3, 23/3, 0, -38/3) the poles are alpha = -1/3, beta = %s, gamma = %s, delta = 0'
      % (sp.nsimplify((d2 + 4*d1).subs({d1: R(-1, 3), d2: R(23, 3)})),
         sp.nsimplify((8*d1 - d4).subs({d1: R(-1, 3), d4: R(-38, 3)}))))
print('   (units kappa^2 K/(D-4)), i.e. exactly GMPW (111)-(114) (see check_K2b).')
af, bf, gf, dfin = sp.symbols('alpha_f beta_f gamma_f delta_f')
print('   finite family: -i alpha_f V[J1] - i beta_f V[P2] + i gamma_f S4 - i delta_f S3 = i kappa^2 [Dc1 V[P1] + Dc2 V[P2]'
      ' + Dc3 S3 + Dc4 S4]')
print('     with (D = 4)  kappa^2 Dc1 = -alpha_f,  kappa^2 Dc2 = 6 alpha_f - beta_f,  kappa^2 Dc3 = -delta_f,'
      '  kappa^2 Dc4 = gamma_f - 8 alpha_f   (check_K2a part E at D = 4)')
print()

print('E. GMPW primitive (99) renormalized with either counterterm Lagrangian')
# GMPW poles, exact in D (111)-(114); their primitive pole part is (alpha_p V[J1] + beta_p V[P2] - gamma_p S4)
# with the factor (aa')^{(4-D)/2} kept inside, cf. X0, X1, X2 of (99).
A0s, A1s = sp.symbols('A0 A1')
alpha_p = -kap2*A1s/(4*(D - 1)*(D - 3)*H**2)
beta_p = 19*kap2*A1s/(12*H**2)
gamma_p = kap2*(A0s + R(3, 2)*A1s)/H**2
delta_p = 0
# audit counterterms chosen through the exact-in-D dictionary of check_K2a (part E)
c1 = -alpha_p/kap2
c2 = ((D - 1)*(D - 2)*alpha_p - beta_p)/kap2
c3 = -delta_p/kap2
c4 = (gamma_p - D*(D - 2)*alpha_p)/kap2
VP1 = {1: 1, 2: D - 2, 3: 0, 4: 0, 5: 2*(D - 2), 6: 0}            # check_K2a part D
gm_ct = {j: -alpha_p*dJ1[j] - beta_p*dP2[j] + (gamma_p if j == 4 else 0) - (delta_p if j == 3 else 0)
         for j in range(1, 7)}
au_ct = {j: kap2*(c1*VP1[j] + c2*dP2[j] + (c3 if j == 3 else 0) + (c4 if j == 4 else 0)) for j in range(1, 7)}
check('the audit counterterm vertices that cancel GMPW\'s poles are the same operator as GMPW\'s (107)-(110), exactly in D',
      all(sp.simplify(gm_ct[j] - au_ct[j]) == 0 for j in range(1, 7)))
# hence, in both cases, the remainder is (primitive pole coefficient) x [(aa')^{(4-D)/2} - 1] inside each structure:
targets = {'X0  d^2 d\'^2[. i delta/(aa\')]': kap2/(96*pi**2),
           'X1  H^2 d.d\'[. i delta]': 19*kap2/(96*pi**2),
           'X2  H^2 grad.grad\'[. i delta]': -5*kap2/(16*pi**2)}
prim = {'X0  d^2 d\'^2[. i delta/(aa\')]': [(-kap2/(4*(D - 1)*(D - 3)*H**2), A1)],
        'X1  H^2 d.d\'[. i delta]': [(-R(19, 12)*kap2/H**2, A1)],
        'X2  H^2 grad.grad\'[. i delta]': [(kap2/H**2, A0), (R(3, 2)*kap2/H**2, A1)]}
for name, terms in prim.items():
    rem = 0
    for coef, Ai in terms:
        rem += sp.limit((coef*Ai*(P**(-(D - 4)/2) - 1)).subs(D, 4 + eps), eps, 0)
    rem = sp.simplify(rem/sp.log(P))
    print('   %-32s remainder = %s x ln(aa\')    (115): %s' % (name, rem, targets[name]))
    check('%s: remainder equals the (115) coefficient for either counterterm Lagrangian' % name.split()[0],
          sp.simplify(rem - targets[name]) == 0)
print('   => the counterterm Lagrangian is not the source of the local ln(aa\') terms; their source is the factor')
print('      (aa\')^{(4-D)/2} that GMPW keep on the poles of the primitive (99).')
print()

print('F. Covariant scale: mu^{D-4} (aa\')^{(4-D)/2} = (mu^2/aa\')^{(D-4)/2}; with mu^2 = mu_hat^2 aa\' it is constant')
muh = sp.Symbol('mu_hat', positive=True)
expr = sp.powsimp((mu**2/P)**((D - 4)/2), force=True).subs(mu, muh*sp.sqrt(P))
check('(mu^2/aa\')^{(D-4)/2} -> mu_hat^{D-4} for mu^2 = mu_hat^2 aa\'', sp.simplify(sp.powsimp(expr, force=True)
                                                                                  - muh**(D - 4)) == 0)
print('   then the pole terms are of exact counterterm form (no ln(aa\') remainder) and the nonlocal logs read')
print('   ln(mu_hat^2 aa\' Dx^2) = ln(y) + const, i.e. the de Sitter (y-calculus) representation used by the audit.')
print()

print('G. Notation (no effect): in (111)-(114) the finite constants are added to coefficients of order kappa^2;')
print('   in (115) they appear as kappa^2 alpha_fin, kappa^2 beta_fin, kappa^2 gamma_fin, kappa^2 delta_fin.')
print('   So alpha_fin(115) = alpha_fin(111)/kappa^2 etc.  We use the (115) normalization below:')
print('   bare delta = kappa^2 [1/(24 pi^2) + delta_fin(115)].')
print()
print('K2c: ALL CHECKS PASSED' if ok_all else 'K2c: SOME CHECKS FAILED')
