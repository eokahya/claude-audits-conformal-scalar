"""check_E3_audit_vs_glavan.py -- task E, input (3): the audit's corrected kernel in the corrected mode equation, and
the comparison with input (2) (GMPW (115)) at the level of the complete source, exactly in k.

Purpose
    (A) The audit's corrected late-time result (fixed; T32, T33, G12): constant source S_tot = (4 pi)^2 c3 + 2/3,
        flat-representation nonlocal source falling like c2(k)/a^2; late-time asymptotics in both frames; the
        condition for no secular growth.
    (B) The audit's corrected tables (covariant representations, T24/T26/T12) minus the flat representation, with the
        full k dependence, from the audit's T33 engine (imported in place, read-only): the contact terms on the tree
        mode, order by order in k/a.
    (C) GMPW's nonlocal terms minus the same flat representation (gmpw115.py).
    (D) Totals: GMPW (115) versus the audit, order by order in k/a.  On the tree mode the counterterm structures act
        only at order (k/a)^0 (H^4 a^2) and (k/a)^2 (H^2 Lap; V[P1] reduces to it); every other order is a parameter-
        free prediction of each calculation.
    (E) End-to-end check: with corresponding constants the two complete sources give the same u~1(eta) at every eta.
    Post-audit comparison: GMPW was not used during the audit; nothing in the audit is changed.

Equations
    Audit: T27 (5) kernel, T31 (4)/T32 pairing, T33 flat representation and representation test, G12 E-route,
    G09 contact contents; GMPW (115).

Method
    Source R(eta, k) of [d_t^2 + H d_t + k^2/a^2] u~1 = R, units kappa^2 u0(0,k) H^4/(4pi)^2, H = 1, eta_i = -1.
    Write R = U(eta) Rhat with U = e^{-ik eta} = e^{ik/a}; a local term on the tree mode gives Rhat = polynomial in
    k/a (at most (k/a)^4: at most four derivatives) with possible ln a.  Series in 1/a and k: exact (sympy).

Expected result
    (A) u~1/u~0 -> ((4pi)^2 c3 + 2/3) ln a + C(k) [kappa^2 H^2/(4pi)^2]; no growth iff c3 = -1/(24 pi^2).
    (B) Rhat(table - flat), n = 0..4: kinetic II' R [-265/6, -9i, -151/6 - 10 ln a, 0, 0], II' canonical
        [5/2, -9i, -10 ln a, 0, 0]; cross III' canonical = R3 [0, 8i/3, 2/3, 0, 0], R2 [797/72, 8i/3, 49/72, -25i/108,
        ...] (its non-counterterm S7, S9 content, compensated by its paired local part); CC-CC I' V5 [161/60, 0, 37/90,
        0, 0], V5b [-277/180, 0, -23/90, 0, 0].
    (C) Rhat(GMPW nonlocal - flat) = (2 ell - 65/6)(k/a)^2 exactly.
    (D) n = 1: audit -9i + 8i/3 + 0 = -19i/3 = GMPW -19i/3 (its beta ln(aa') term); n = 2 ln a: -10 = -10 (its gamma
        ln(aa') term); n = 3, 4: 0 = 0; n = 0 and the n = 2 constant are the free H^4 a^2 and H^2 Lap counterterms:
        16 pi^2 c3 + 2/3 = -16 pi^2 delta_fin.
    (E) |u~1(GMPW) - u~1(audit)| at quadrature precision for corresponding constants.
    Ends with 'E3: ALL CHECKS PASSED'.
Runtime: about 30-60 s (one script at a time).
"""
import os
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
HERE = os.path.dirname(os.path.abspath(__file__))
T33_DIR = os.path.normpath(os.path.join(HERE, '..', '..', 'T33'))
R = sp.Rational
I = sp.I
pi = sp.pi
ok = True


def check(cond, msg):
    global ok
    print(('  [ok]   ' if cond else '  [FAIL] ') + msg)
    ok = ok and bool(cond)


k, eta, ell = G.k, G.eta, G.ell
x = sp.Symbol('x')          # x = k/a
La = sp.Symbol('La')        # ln a
c3 = sp.Symbol('c3', real=True)

print('E3. The audit\'s corrected result in the corrected mode equation, and the comparison with GMPW (115)')
print('    units: R in kappa^2 u0(0,k) H^4/(4pi)^2, u~1/u~0 in kappa^2 H^2/(4pi)^2; H = 1; R = U Rhat, U = e^{ik/a}')

# ------------------------------------------------------------------------------------------------------------ A
print('\nA. Input (3): the audit\'s corrected kernel (T27 (5)) with its local part')
p = EI.AUDIT['pairing']
reg = p['four_point'] + p['kinetic'] + p['cross'] + p['cc_cc']
S_tot = 16*pi**2*c3 + reg
print(f"   pairing of the constant source (ledger, c3 = 0): 4-point {p['four_point']}, kinetic {p['kinetic']}, "
      f"cross {p['cross']}, CC-CC {p['cc_cc']}  ->  S_tot = (4 pi)^2 c3 + {reg}")
check(reg == R(2, 3), 'booking-independent regulated constant 2/3 (T31, T32, G10b, G12a)')
cF = {s: G.series_coeffs(F.S_expr(s)/16, 4, 4, with_ell=True) for s in ('kinetic', 'cross', 'total')}
check(all(key[0] >= 2 for key in cF['total']), 'flat-representation nonlocal source: no a^0, a^-1 term through k^4 '
      '(falls like c2(k)/a^2 at every k; T33, G12b)')
check(cF['total'].get((2, 0)) == -7, 'c2(0) = -7 (T33, G12b)')
P1 = GL.late_solution(S_tot, 1)
print(f'   corrected operator: (theta^2 + theta) P = S_tot  ->  u~1/u~0 -> {sp.expand(P1)}')
print('   rescaled frame:  u~ -> (1/sqrt(2k)) e^{-ik eta} {1 + kappa^2 H^2 [c3 + 1/(24 pi^2)] ln a + kappa^2 C(k)}')
print('   physical frame:  u_CC -> (1/sqrt(2k)) {(1 + kappa^2 C(k))/a + (G H^2/pi)(16 pi^2 c3 + 2/3) ln(a)/a + ...}')
print('   resummed: nu = sqrt(1/4 + kappa^2 H^2 [c3 + 1/(24 pi^2)]), delta m^2 = -kappa^2 H^4 [c3 + 1/(24 pi^2)]')
c3_nogrowth = sp.solve(S_tot, c3)[0]
check(sp.simplify(c3_nogrowth + 1/(24*pi**2)) == 0, 'no secular growth iff c3 = -1/(24 pi^2) (the no-induced-mass '
      'condition); Dc1, Dc2, Dc4 enter only C(k) and falling terms')

# ------------------------------------------------------------------------------------------------------------ B
print('\nB. The audit\'s corrected tables minus the flat representation (T33 engine, imported read-only from code/T33)')
sys.dont_write_bytecode = True                          # write nothing into the audit's code/T33 folder
sys.path.insert(0, T33_DIR)
import derived as T33D                                     # noqa: E402  (code/T33/derived.py, unchanged)
t0 = time.time()
res = T33D.assemble_corrected(N=4, order=4, M=4)
print('   T33 engine: all seven corrected representations through k^4, a^-4')
sys.stdout.flush()
print(f'[T33 engine {time.time() - t0:.0f} s]', file=sys.stderr)
SECTOR = {'I': None, 'II': 'kinetic', 'III': 'cross'}
hat = {}
for key in res:
    T_, rep = key
    tot = res[key]['total']
    vals = []
    for n in range(5):
        c_const = tot.get((n, 0, n), 0)
        c_ln = tot.get((n, 1, n), 0)
        fl = cF[SECTOR[T_]].get((n, n), 0) if SECTOR[T_] else 0
        fl0 = sp.expand(fl).subs(ell, 0)
        vals.append(sp.expand(c_const - fl0 + c_ln*La))
    poly = sum(vals[n]*x**n for n in range(5))
    h = sp.expand(sp.series(poly*sp.exp(-I*x), x, 0, 5).removeO())
    hat[key] = [sp.simplify(h.coeff(x, n)) for n in range(5)]
    print(f"   Table {T_}' [{rep:9s}] Rhat(table - flat), n = 0..4: {hat[key]}")
for key in [('II', 'R'), ('II', 'canonical'), ('III', 'canonical'), ('III', 'R3'), ('I', 'V5'), ('I', 'V5b')]:
    check(hat[key][3] == 0 and hat[key][4] == 0, f"Table {key[0]}' [{key[1]}]: no (k/a)^3, (k/a)^4 contact term")
# R2: non-counterterm S7, S9 content -(25/216)(S7 + 4 S9) (G09), on the tree mode
s7 = GL.rhs(7, '1')
s9 = GL.rhs(9, '1')
r2_pred = sp.expand(-R(25, 216)*(s7 + 4*s9))
r2_pred_hat = sp.simplify(sp.expand(sp.series(sp.expand(r2_pred*sp.exp(-I*k*GL.eps)), GL.eps, 0, 4).removeO())
                          .coeff(GL.eps, 3)/k**3)
check(sp.simplify(hat[('III', 'R2')][3] - r2_pred_hat) == 0,
      f"Table III' [R2]: (k/a)^3 term {hat[('III', 'R2')][3]} = on-shell value of its non-counterterm content "
      "-(25/216)(S7 + 4 S9) (G09), which its paired local part (T25 d7, d9) cancels")
check(hat[('II', 'R')][1] == -9*I and hat[('II', 'canonical')][1] == -9*I, 'kinetic: (k/a) coefficient -9i in both '
      'representations')
check(all(hat[('III', r)][1] == 8*I/3 for r in ('canonical', 'R3', 'R2')), 'cross: (k/a) coefficient 8i/3 in all three')
check(hat[('I', 'V5')][1] == 0 and hat[('I', 'V5b')][1] == 0, 'CC-CC: (k/a) coefficient 0 in both bookings')
check(all(sp.expand(hat[key][2]).coeff(La) == (-10 if key[0] == 'II' else 0) for key in hat),
      '(k/a)^2 ln a coefficient: -10 (kinetic), 0 (cross, CC-CC)')
check(sp.simplify(hat[('II', 'R')][2] - hat[('II', 'canonical')][2] + R(151, 6)) == 0,
      'kinetic R - canonical at (k/a)^2: -151/6 = on-shell value of G09\'s [R - canonical] S4 content 151/6')

# ------------------------------------------------------------------------------------------------------------ C
print('\nC. GMPW\'s nonlocal terms minus the flat representation (same mu = H/2 reference)')
cG = G.series_coeffs(G.sigma_nl(), 6, 6, with_ell=False)
cFt = G.series_coeffs(F.S_expr('total')/16, 6, 6, with_ell=True)
keys = sorted(set(cG) | set(cFt))
off = [key for key in keys if key[0] != key[1] and sp.simplify(cG.get(key, 0) - cFt.get(key, 0)) != 0]
check(not off, 'all off-diagonal coefficients a^-m k^n (m != n) through k^6, a^-6 are equal: the nonlocal parts agree')
diag = [sp.expand(cG.get((n, n), 0) - cFt.get((n, n), 0)) for n in range(7)]
poly = sum(diag[n]*x**n for n in range(7))
hG = sp.expand(sp.series(poly*sp.exp(-I*x), x, 0, 7).removeO())
hGn = [sp.simplify(hG.coeff(x, n)) for n in range(7)]
print('   Rhat(GMPW nonlocal - flat), n = 0..6:', hGn)
check(hGn[2] == 2*ell - R(65, 6) and all(hGn[n] == 0 for n in (0, 1, 3, 4, 5, 6)),
      'Rhat(GMPW nonlocal - flat) = (2 ell - 65/6) (k/a)^2 exactly: a single H^2 Lap-type contact term')
mp.mp.dps = 25
dev = 0
for ev in ('-0.7', '-0.3', '-0.05', '-0.001'):
    for kv in ('0.3', '1', '3'):
        d = G.sigma_nl_num(ev, kv) - G.sigma_flat_num(ev, kv) + mp.mpf(65)/6*mp.mpf(kv)**2*mp.expj(-mp.mpf(kv)*mp.mpf(ev))
        dev = max(dev, abs(d))
print(f'   numerically, max |Sigma_GMPW,nl - Sigma_flat + (65/6) k^2 U| over eta = -0.7..-0.001, k = 0.3, 1, 3: '
      f'{mp.nstr(dev, 3)}')
check(dev < mp.mpf('1e-15'), 'the identity holds pointwise at these sample points, not only in the late-time series')

# ------------------------------------------------------------------------------------------------------------ D
print('\nD. Complete sources, order by order in x = k/a (Rhat; audit in the representation II\' canonical + III\' canonical')
print('   + I\' V5, whose renormalized local part is of counterterm form: on the tree mode S3 acts at x^0, S4 and V[P1]')
print('   at x^2, V[P2] not at all)')
dh, gh = G.dh, G.gh
s4 = sp.Symbol('s4')
reps = [('II', 'canonical'), ('III', 'canonical'), ('I', 'V5')]
audit = [sp.expand(sum(hat[key][n] for key in reps)) for n in range(5)]
pd = EI.AUDIT['pairing_detail']
tab0 = {key[0]: hat[key][0] for key in reps}
print(f"   x^0: table constants {tab0}; paired local d3 {pd['local_d3']}; 4-point {p['four_point']}; plus (4 pi)^2 c3")
check(all(sp.simplify(tab0[T_] + pd['local_d3'][T_] - pd['sector_total'][T_]) == 0 for T_ in tab0),
      'table constant + paired local d3 per sector = kinetic 0, cross -5/3, CC-CC 1/3 (T31 (4), G09): x^0 total = S_tot')
audit[0] = S_tot
audit[2] = sp.expand(audit[2] - s4)                    # s4: S4 (H^2 Lap) coefficient of the renormalized local part
s_loc = sp.expand(sum(v[0] for v in G.local_sources().values()))      # Sigma_loc/U as a function of a
rl = sp.expand((s_loc/G.a**2).subs(sp.log(G.a), La).subs(G.a, k/x))  # Rhat_loc as a polynomial in x
gm = [sp.expand(rl.coeff(x, n)) for n in range(5)]
gm[2] = sp.expand(gm[2] + hGn[2].subs(ell, 0))         # plus the nonlocal contact term (mu = H/2)
labels = ['x^0', 'x^1', 'x^2', 'x^3', 'x^4']
status = ['H^4 a^2 counterterm (c3 <-> delta_fin)', 'counterterm independent',
          'ln a: counterterm independent; constant: H^2 Lap counterterm', 'counterterm independent',
          'counterterm independent']
print('   order  audit (3)                             GMPW (2)                          status')
for n in range(5):
    print(f'   {labels[n]:6s} {str(audit[n]):37s} {str(gm[n]):33s} {status[n]}')
check(sp.simplify(audit[1] - gm[1]) == 0 and gm[1] == -19*I/3,
      'x^1: audit -9i + 8i/3 + 0 = -19i/3 = GMPW -19i/3 (from its beta ln(aa\') term alone)')
check(sp.expand(audit[2]).coeff(La) == -10 and sp.expand(gm[2]).coeff(La) == -10,
      'x^2 ln a: audit -10 (kinetic table) = GMPW -10 (from its gamma ln(aa\') term alone)')
check(all(sp.simplify(v) == 0 for v in (audit[3], audit[4], gm[3], gm[4])), 'x^3, x^4: 0 = 0')
dfin = sp.Symbol('delta_fin')
sol_c3 = sp.solve(sp.Eq(audit[0], gm[0].subs(dh, 16*pi**2*dfin)), c3)[0]
print(f'   x^0: S_tot = -16 pi^2 delta_fin  <=>  c3 = {sol_c3}   (bare: kappa^2 c3 = -delta, GMPW (114), K2a)')
check(sp.simplify(sol_c3 + dfin + 1/(24*pi**2)) == 0, 'identification c3 = -delta_fin - 1/(24 pi^2)')
s4_sol = sp.solve(sp.Eq(audit[2].subs(La, 0), gm[2].subs(La, 0)), s4)[0]
print(f'   x^2 constant: matched by the free S4 constant, s4 = {s4_sol} (mu = H/2; in general gh + 3 ell)')
print('   => the complete one-loop sources of (115) and of the audit differ only by the two counterterm structures that')
print('      act on the tree mode; the ln(aa\') terms of (115) carry exactly the counterterm-independent contact content')
print('      of the audit\'s covariant tables relative to the flat representation.')

# ------------------------------------------------------------------------------------------------------------ E
print('\nE. End-to-end: u~1/u~0 from the two complete sources with corresponding constants (k/H = 1, a0 = 1.25)')
mpq = lambda r: mp.mpf(sp.Rational(r).p)/sp.Rational(r).q
kv, e0 = mp.mpf(1), mp.mpf('-0.8')
AV = [mp.mpf(10)**n for n in (2, 3, 4, 5, 6)]
NS = [mp.log(v) for v in AV]
FG_nl = MS.cumulative(lambda e: G.sigma_nl_num(e, kv), kv, e0, NS, h=0.5)
F_flat = MS.cumulative(lambda e: G.sigma_flat_num(e, kv), kv, e0, NS, h=0.5)
F_gln = MS.cumulative(lambda e: 10*kv**2*mp.log(-e)*mp.expj(-kv*e), kv, e0, NS, h=0.5)    # Rhat = -10 ln a x^2
F_x2 = MS.cumulative(lambda e: kv**2*mp.expj(-kv*e), kv, e0, NS, h=0.5)                  # Rhat = x^2
for case, (dh_v, gh_v) in {'delta_fin = 0, gamma_fin = 0': (0, 0), 'delta_fin = -1/(24 pi^2), gamma_fin = 1/(16 pi^2)': (
        -R(2, 3), 1)}.items():
    S_tot_v = -dh_v                                                  # corresponding audit constant
    c2A = sp.expand(audit[2].subs(La, 0).subs(s4, s4_sol)).subs(gh, gh_v)   # audit x^2 constant (= GMPW's)
    rows = []
    for i in range(5):
        Fc = MS.F_const(-1/AV[i], kv, e0)
        Fb = mpq(19)/3*MS.F_inv(-1/AV[i], kv, e0)                    # Rhat = -(19i/3) x  <=>  Sigma = (19/3)(ik/eta) U
        FG = FG_nl[i] + Fb + F_gln[i] - mpq(gh_v)*F_x2[i] - mpq(dh_v)*Fc
        FA = F_flat[i] + mpq(S_tot_v)*Fc + Fb + F_gln[i] + mpq(c2A)*F_x2[i]
        rows.append((FG, FA))
    mx = max(abs(r[0] - r[1]) for r in rows)
    gG, CG = MS.fit_lna([r[0] for r in rows], AV)
    print(f'   {case}:  audit S_tot = {S_tot_v}, x^2 constant = {c2A};  max |F_GMPW - F_audit| = {mp.nstr(mx, 3)};'
          f'  growth coefficient {mp.nstr(gG, 6)}')
    check(mx < mp.mpf('1e-15'), f'{case}: identical one-loop mode functions at a = 1e2..1e6')
    check(abs(gG - S_tot_v) < mp.mpf('1e-6'), f'{case}: growth coefficient = S_tot = -16 pi^2 delta_fin = {S_tot_v}')

print('\nE3: ALL CHECKS PASSED' if ok else '\nE3: SOME CHECKS FAILED')
sys.stdout.flush()
print(f'[runtime {time.time() - t_start:.0f} s]', file=sys.stderr)
