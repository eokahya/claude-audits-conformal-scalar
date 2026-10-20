"""check_E2_glavan.py -- task E, input (2): GMPW's renormalized self-mass (115) in the corrected mode equation.

Purpose
    Insert the complete renormalized self-mass (115) of D. Glavan, S. P. Miao, T. Prokopec, R. P. Woodard,
    Phys. Rev. D 101, 106016 (2020) (GMPW) -- its three nonlocal terms and all its local terms, including the
    ln(aa') terms -- into the rescaled-frame Schwinger-Keldysh mode equation with the corrected operator
    (audit T29: d_t^2 + H d_t; tree mode e^{-ik eta}/sqrt(2k)), keep alpha_fin, beta_fin, gamma_fin, delta_fin and
    mu symbolic, and obtain the late-time one-loop mode function exactly in k (no simplification (54)).
    Post-audit comparison: GMPW was not used during the audit; nothing in the audit is changed.

Equations
    GMPW (115) [p. 19-20], (114), (99) [p. 17], (116), (119), (120) [pp. 20-21]; audit: SK rule K17, operator T29.

Method (formulas in gmpw115.py and README.md)
    A  transcription of (115);
    B  local terms on the tree mode, two independent methods (pull-out; product rule with delta-derivatives);
    C  nonlocal terms exactly in k with the retarded Fourier transform 4 pi^2 Lam(D) and the audit's E-route
       (copied G12 code): T1 in two forms (operators pulled out / d'^2 integrated by parts), T2, T3; checks: the
       two T1 forms agree; k -> 0 limit for all a; no a^0, a^-1 term through k^6 a^-6; mu-dependence; numerics;
    D  late-time solution: non-falling source, exact particular solution, end-to-end numerical solution at
       k/H = 0.3, 1, 3 with exact closed forms for the two singular local sources; frames, constants, conditions.

Expected result
    alpha_fin, beta_fin and the alpha ln(aa') term give no source at any k; Sigma_loc/U = -dh a^2 - (19/3) i k a
    - (10 ln a + gh) k^2 (dh = 16 pi^2 delta_fin, gh = 16 pi^2 gamma_fin); the nonlocal source falls like 1/a^2 at
    every k and equals -(21a^2 - 34a + 19)/(3(a-1)^4) at k = 0 (the audit's flat (54) source); mu enters only via
    gh + 3 ln(4 mu^2/H^2).  Late time: u~1/u~0 -> -16 pi^2 delta_fin ln a + C(k) [units kappa^2 H^2/(4pi)^2]:
    u~ -> u~0 {1 - kappa^2 H^2 delta_fin ln a + kappa^2 C},  u_CC -> (1/sqrt(2k)){(1 + kappa^2 C)/a
    - 16 pi G H^2 delta_fin ln(a)/a}.  delta_fin = 0 removes every secular term; delta = 0 (no bare counterterm) gives
    +(2/3) kappa^2 H^2/(4pi)^2 ln a.  Ends with 'E2: ALL CHECKS PASSED'.
Runtime: about 10 s (one script at a time).
"""
import sys
import time
import sympy as sp
import mpmath as mp
import e_inputs as EI
import gmpw115 as G
import g12_flat as F
import g12_local as GL
import modesolve as MS

t_start = time.time()
R = sp.Rational
pi = sp.pi
ok = True


def check(cond, msg):
    global ok
    print(('  [ok]   ' if cond else '  [FAIL] ') + msg)
    ok = ok and bool(cond)


k, eta, L0, L1, ell = G.k, G.eta, G.L0, G.L1, G.ell
a = G.a
dh, gh = G.dh, G.gh
U = G.U

print('E2. GMPW (115) inserted into the corrected rescaled-frame mode equation (post-audit comparison)')
print('    units: H = 1; Sigma in kappa^2 u0/(16 pi^2); R = eta^2 Sigma in kappa^2 u0 H^4/(4pi)^2;')
print('    u~1/u~0 in kappa^2 H^2/(4pi)^2 = G H^2/pi;  dh = 16 pi^2 delta_fin, gh = 16 pi^2 gamma_fin, ell = ln(4mu^2/H^2)')

# ---------------------------------------------------------------------------------------------------------- A
print('\nA. Transcription (GMPW arXiv:2003.02549v2, 200 dpi renders)')
for key in ('eq115_local', 'eq115_nonlocal', 'eq114', 'eq99_finite_local', 'eq116_120'):
    v = EI.GMPW[key]
    print(f"   {v['src']}: {v.get('latex', v.get('expr'))}")

# ---------------------------------------------------------------------------------------------------------- B
print('\nB. Local terms of (115) on the tree mode g = exp(-ik eta + ik.x): source s = Sigma/U (units kappa^2/(16pi^2))')
src = G.local_sources()
for lab, (s1, s2) in src.items():
    print(f'   {lab:16s} pull-out: {str(s1):24s} product rule: {str(s2):24s}')
    check(sp.simplify(s1 - s2) == 0, f'{lab}: the two methods agree')
expect = {"alpha ln(aa')": 0, 'alpha_fin': 0, "beta ln(aa')": -19*sp.I*k*a/3, 'beta_fin': 0,
          "gamma ln(aa')": -10*k**2*sp.log(a), 'gamma_fin': -gh*k**2, 'delta_fin': -dh*a**2}
for lab, val in expect.items():
    check(sp.simplify(src[lab][0] - val) == 0, f'{lab}: s = {val}')
s_loc = sp.expand(sum(v[0] for v in src.values()))
print('   Sigma_loc/U =', s_loc)
# physical-time source R = eta^2 Sigma = U * a^-2 * s
R_loc_hat = sp.expand(s_loc/a**2)
print('   R_loc/U = a^-2 s =', R_loc_hat, '  -> non-falling part:', sp.limit(R_loc_hat, a, sp.oo))
check(sp.limit(R_loc_hat, a, sp.oo) == -dh, 'only delta_fin gives a non-falling local source (R -> -dh)')
print('   the beta ln(aa\') term gives R ~ k/a and the gamma terms R ~ k^2 (ln a)/a^2: falling; alpha_fin, beta_fin and')
print('   the alpha ln(aa\') term vanish on the tree mode at every k, because d^2 g = 0.')

# ---------------------------------------------------------------------------------------------------------- C
print('\nC. Nonlocal terms of (115) exactly in k (initial time eta_i = -1/H, i.e. a = 1)')
S1A, S1B = G.sigma1_A(), G.sigma1_B()
check(not S1B.has(L0) and not S1B.has(L1), 'T1, operators pulled out: Lam(T), Lam\'(T) drop out (elementary boundary terms)')
check(sp.simplify(sp.expand((S1A - S1B).rewrite(sp.exp))) == 0,
      'T1: operators pulled out (E-route) = d\'^2 integrated by parts (independent form)')
Snl = G.sigma_nl()
# C2: k -> 0
lt = sp.log(F.T)
S0 = sp.limit(sp.expand(Snl.subs({L0: F.T*(2*lt - 2), L1: 2*lt})), k, 0)
Rnl0 = sp.factor(sp.simplify((eta**2*S0).subs(eta, -1/a)))
r_a = -(21*a**2 - 34*a + 19)/(3*(a - 1)**4)
print('   k -> 0:  R_nl(a) =', Rnl0)
check(sp.simplify(Rnl0 - r_a) == 0, 'k -> 0 (= C (54)): R_nl = -(21a^2 - 34a + 19)/(3(a-1)^4) for all a > 1')
Rflat0 = sp.simplify((eta**2*F.S_k0_exact('total')/16).subs(eta, -1/a))
check(sp.simplify(Rnl0 - Rflat0) == 0 and not Rflat0.has(ell),
      "k -> 0: identical to the audit's flat-representation source (G12 S_k0_exact; = every corrected table minus its "
      "(54) constant, G12b B5); mu drops out")
# C3: series
N_, M_ = 6, 6
cG = G.series_coeffs(Snl, N_, M_, with_ell=False)
low = {key: v for key, v in cG.items() if key[0] < 2}
check(not low, f'series through k^{N_}, a^-{M_}: no a^0 or a^-1 term at any order (R_nl falls like 1/a^2 for every k)')
print('   coefficient of a^-2 k^n (n = 0..6):', [cG.get((2, n), 0) for n in range(N_ + 1)])
check(cG.get((2, 0), 0) == -7, 'a^-2 k^0 coefficient -7 (equal to the audit\'s c2(0) = -7, T33/G12b)')
# C4: mu
check(sp.simplify(sp.diff(Snl, ell) + 3*k**2*U) == 0,
      'mu-dependence: dSigma/d ell = -3 k^2 U = 3 x (dSigma/d gh): only the combination gh + 3 ell enters')
# C5: numerics
mp.mp.dps = 25
print('   numerical a^2 R_nl(a, k) = Sigma_nl(eta = -1/a, k) (closed-form Lam, mu = H/2):')
for kv in ('0.3', '1', '3'):
    vals = [G.sigma_nl_num(-mp.mpf(10)**(-n), kv) for n in (2, 4, 6)]
    print(f'     k = {kv}: a = 1e2, 1e4, 1e6: ' + ', '.join(mp.nstr(v, 10) for v in vals))
    check(abs(vals[2] - vals[1]) < 1e-3*abs(vals[1]) + mp.mpf('1e-12'),
          f'k = {kv}: a^2 R_nl = Sigma_nl tends to a constant (R_nl ~ c2(k)/a^2, falling)')

# ---------------------------------------------------------------------------------------------------------- D
print('\nD. Late-time one-loop mode function')
La = GL.La
print('   non-falling source (a^0 part of R = eta^2 Sigma): nonlocal 0 (C3), local -dh (B)  ->  R -> -dh')
P1 = GL.late_solution(-dh, 1)
P3 = GL.late_solution(-dh, 3)
print(f'   exact particular solution of (theta^2 + c theta) P = -dh: c = 1 (corrected operator) {P1};'
      f'  c = 3 (printed C (27)) {P3}')
check(sp.simplify(P1 + dh*La) == 0, 'corrected operator: u~1/u~0 -> -dh ln a = -16 pi^2 delta_fin ln a')
print('   end-to-end numerical solution, zero data at a0 = 1.25 (eta0 = -0.8), memory from a = 1; fit through a = 1e2..1e6')
print('   of  g ln a + C + (c1 + c2 ln a)/a + c3/a^2:')
AV = [mp.mpf(10)**n for n in (2, 3, 4, 5, 6)]
NS = [mp.log(x) for x in AV]
e0 = mp.mpf('-0.8')
gsum = {}
for kv in (mp.mpf('0.3'), mp.mpf(1), mp.mpf(3)):
    comps = {
        'nonlocal T1+T2+T3 (mu = H/2)': MS.cumulative(lambda e: G.sigma_nl_num(e, kv), kv, e0, NS, h=0.5),
        "beta ln(aa') [exact F_inv]": [mp.mpf(19)/3*MS.F_inv(-1/x, kv, e0) for x in AV],
        "gamma ln(aa')": MS.cumulative(lambda e: 10*kv**2*mp.log(-e)*mp.expj(-kv*e), kv, e0, NS, h=0.5),
        'per unit gh': MS.cumulative(lambda e: -kv**2*mp.expj(-kv*e), kv, e0, NS, h=0.5),
        'per unit dh [exact F_const]': [-MS.F_const(-1/x, kv, e0) for x in AV],
    }
    print(f'   k/H = {mp.nstr(kv, 2)}:')
    for lab, vals in comps.items():
        gfit, Cfit = MS.fit_lna(vals, AV)
        print(f'     {lab:30s} g = {mp.nstr(gfit, 6):26s} C = {mp.nstr(Cfit, 10)}')
        target = -1 if 'dh' in lab else 0
        check(abs(gfit - target) < mp.mpf('1e-6'), f'{lab}: growth coefficient {target} per unit ln a')
        if 'per unit' not in lab:
            gsum[kv] = gsum.get(kv, 0) + gfit

print('\n   Result for input (2) (all k, any initial time; units restored):')
print('     rescaled frame:  u~ -> (1/sqrt(2k)) e^{-ik eta} {1 - kappa^2 H^2 delta_fin ln a + kappa^2 C(k)} + O(kappa^2 k ln(a)/a)')
print('     physical frame:  u_CC = u~/a -> (1/sqrt(2k)) {(1 + kappa^2 C(k))/a - 16 pi G H^2 delta_fin ln(a)/a + ...}')
print('     resummed: u~ ~ a^(nu - 1/2), u_CC ~ a^(nu - 3/2), nu = sqrt(1/4 - kappa^2 H^2 delta_fin):'
      ' a de Sitter mass shift delta m^2 = kappa^2 H^4 delta_fin')
print('     constants: delta_fin -> the only secular term; gamma_fin and mu -> only C(k) and falling terms, through')
print('     gamma_fin + (3/(16 pi^2)) ln(4 mu^2/H^2); alpha_fin, beta_fin -> no effect at all (their structures annihilate')
print('     the tree mode); the ln(aa\') terms of (115) -> only C(k) and falling terms.')
check(all(abs(v) < mp.mpf('1e-6') for v in gsum.values()),
      'delta_fin = 0: total growth coefficient (nonlocal + all ln(aa\') terms, any gamma_fin, mu) is 0 at k/H = 0.3, 1, 3 '
      '-> no secular growth (GMPW pp. 21-22 expect this; here it is computed)')
# zero bare delta
d_fin_zero_bare = -EI.GMPW['eq114']['finite_part']
coef = sp.nsimplify(-16*pi**2*d_fin_zero_bare)
print(f'   zero bare H^4 a^2 counterterm (delta = 0 in (114)): delta_fin = -1/(24 pi^2) -> u~1/u~0 -> {coef} ln a')
check(coef == R(2, 3), 'delta = 0 gives +2/3 (units kappa^2 H^2/(4pi)^2): the audit\'s value at c3 = 0')
h4 = sp.nsimplify(16*pi**2*EI.GMPW['eq99_finite_local']['H4a2'])
bb = sp.nsimplify(16*pi**2*EI.GMPW['eq98_bb_H4a2']['H4a2'])
print(f'   cross-check from the primitive (99): finite H^4 a^2 coefficient x 16 pi^2 = {h4}; of which (98) bb: {bb}')
check(h4 == R(2, 3) and bb == R(1, 3), '(99) gives 2/3 and (98) gives 1/3 (the audit: total 2/3, CC-CC 1/3; K2g per diagram)')

print('\nE2: ALL CHECKS PASSED' if ok else '\nE2: SOME CHECKS FAILED')
sys.stdout.flush()
print(f'[runtime {time.time() - t_start:.0f} s]', file=sys.stderr)
