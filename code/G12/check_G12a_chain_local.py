"""check_G12a_chain_local.py -- G12 part A: from the corrected self-mass to the late-time mode function.

Purpose
    Re-derive, with G12's own code, every link between the corrected self-mass and the late-time u~, u_CC:
    A1  the mode operator: C (26) in physical time; the printed operator of C (27); the physical frame (C (57));
    A2  the late-time response of every local delta^4 structure S1..S9 (T10 basis), with weight 1 or ln(aa');
    A3  the corrected local source: counterterm family, 4-point term, Paper A's hidden terms (G09), the
        finite non-counterterm R2 terms d7, d9 (G05/G09), and the printed artifacts (9/40 S6, B VI row 11);
    A4  the coefficient of ln a for a constant source, from the EXACT massive mode (Hankel functions);
    A5  the final corrected late-time result (ledger pairings), booking independence, the c3 = 0 and
        no-induced-mass values; the printed operator for comparison.
Equations: C (23), (26), (27), (43), (44), (57), (58); ledger T29-1, T29 (4)-(6), T31 (4), T32 (5), G09, G10.
Method: sympy (exact), mpmath (Hankel functions, 30 digits).
Expected result: all assertions pass; final line 'G12a: ALL CHECKS PASSED'.
Runtime: about 10 s.
"""
import sympy as sp
import mpmath as mp
import g12_local as L

R = sp.Rational
ok = True


def check(cond, msg):
    global ok
    print(('  [ok]   ' if cond else '  [FAIL] ') + msg)
    ok = ok and bool(cond)


# ------------------------------------------------------------------------------------------------------- A1
print("A1. Mode operator (C (26) -> physical time), printed operator of C (27), physical frame")
t, H, kk = sp.symbols('t H k', positive=True)
a_t = sp.exp(H*t)
eta_t = -sp.exp(-H*t)/H
for f in (lambda e: e**5*sp.exp(2*sp.I*e), lambda e: sp.cos(3*e) + e**2):
    ft = f(eta_t)
    e = sp.Symbol('e')
    lhs = (-sp.diff(f(e), e, 2) - kk**2*f(e)).subs(e, eta_t)          # (-d_eta^2 - k^2) f
    rhs = -a_t**2*(sp.diff(ft, t, 2) + H*sp.diff(ft, t) + kk**2*ft/a_t**2)
    check(sp.simplify(lhs - rhs) == 0, "-d_eta^2 - k^2 = -a^2 [d_t^2 + H d_t + k^2/a^2]  (test function)")
u0 = sp.exp(-sp.I*kk*eta_t)/sp.sqrt(2*kk)
der = sp.simplify(sp.diff(u0, t, 2) + H*sp.diff(u0, t) + kk**2*u0/a_t**2)
prt = sp.simplify((sp.diff(u0, t, 2) + 3*H*sp.diff(u0, t) + kk**2*u0/a_t**2)/u0)
check(der == 0, "derived operator annihilates the tree mode u0 = e^{-ik eta}/sqrt(2k)")
check(sp.simplify(prt - (-2*sp.I*kk*H/a_t)) == 0, f"printed operator on u0: {prt} * u0  (= -2ikH/a, ledger T29-1)")
uu = sp.Function('u')(t)
lhs = sp.diff(a_t*uu, t, 2) + H*sp.diff(a_t*uu, t) + kk**2*a_t*uu/a_t**2
rhs = a_t*(sp.diff(uu, t, 2) + 3*H*sp.diff(uu, t) + 2*H**2*uu + kk**2*uu/a_t**2)
check(sp.simplify(lhs - rhs) == 0, "[d_t^2 + H d_t + k^2/a^2](a u) = a [d_t^2 + 3H d_t + 2H^2 + k^2/a^2] u  (u = u~/a)")

# ------------------------------------------------------------------------------------------------------- A2
print("\nA2. Late-time response of the local structures (unit coefficient of +i kappa^2 w S_j delta^4 in -iM~^2)")
print("    RHS(27) in units kappa^2 u0(0,k) H^4 (H = 1, eps = 1/a, La = ln a); u~1 in units kappa^2 u0(0,k) H^2")
expected = {(2, 'ln'): -3, (3, '1'): 1, (3, 'ln'): 2*L.La, (6, 'ln'): 1}     # T29 (5) / chapter Step 6c
print(f"    {'structure':22s} {'w':6s} {'non-falling RHS':18s} {'u~1 (c=1)':22s} {'u~1 (c=3)':22s}")
for j in range(1, 10):
    for w in ('1', 'ln'):
        nf = L.nonfalling(L.rhs(j, w))
        exp_nf = expected.get((j, w), 0)
        u1d = L.late_solution(nf, 1) if nf != 0 else 0
        u1p = L.late_solution(nf, 3) if nf != 0 else 0
        print(f"    {L.S_NAMES[j]:22s} {('1' if w == '1' else 'ln(aa)'):6s} {str(nf):18s} {str(u1d):22s} {str(u1p):22s}")
        check(sp.simplify(nf - exp_nf) == 0, f"S{j}, w={w}: non-falling part {nf} (T29 (5): {exp_nf})")

# ------------------------------------------------------------------------------------------------------- A3
print("\nA3. Corrected local source")
dc1, dc2, dc3, dc4 = sp.symbols('Dc1 Dc2 Dc3 Dc4')
ct = sp.expand(dc1*L.rhs_combo(L.VERTICES['V[P1]']) + dc2*L.rhs_combo(L.VERTICES['V[P2]'])
               + dc3*L.rhs_combo(L.VERTICES['V[P3]']) + dc4*L.rhs_combo(L.VERTICES['V[P4]']))
ct_exp = sp.expand((dc3 + (8*dc1 - dc4)*L.k**2*L.eps**2)*sp.exp(sp.I*L.k*L.eps))
check(sp.simplify(ct - ct_exp) == 0,
      "counterterm family (C (43'), V[P2] = H^2 d^2): RHS = [Dc3 + (8 Dc1 - Dc4) k^2/a^2] e^{-ik eta}  (Dc2 drops out)")
check(L.nonfalling(ct) == dc3, "  non-falling part: Dc3 only (ledger T29 (4))")
# Paper A hidden terms (G09), units 1/(4pi)^2
hid = {'V5': (R(31, 60), R(161, 60), R(-37, 90)), 'V5b': (R(-47, 180), R(-277, 180), R(23, 90))}
for b, (h2, h3, h4) in hid.items():
    e = sp.expand(h2*L.rhs_combo(L.VERTICES['V[P2]']) + h3*L.rhs(3) + h4*L.rhs(4))
    check(L.nonfalling(e) == h3, f"Paper A hidden local terms ({b}): non-falling part h3 = {h3}; rest falls")
# R2 non-counterterm terms (G05; compensated by the R2 table, G09)
e = sp.expand(R(25, 216)*L.rhs(7) + R(25, 54)*L.rhs(9))
check(sp.simplify(e - R(25, 108)*sp.I*L.k**3*L.eps**3*sp.exp(sp.I*L.k*L.eps)) == 0,
      "R2 finite d7 S7 + d9 S9 (25/216, 25/54): RHS = (25/108) i k^3/a^3 e^{-ik eta} -> falls (T29 (4))")
e = sp.expand(R(-37, 36)*(L.rhs(7) + 4*L.rhs(9)))
check(L.nonfalling(e) == 0, "printed B VI row 11 x-scheme remainder -(37/36)(S7 + 4 S9) (G09): falls")
check(L.nonfalling(R(9, 40)*L.rhs(6)) == 0, "printed A 9/40 S6 artifact (T11-4): falls")
check(L.nonfalling(2*L.rhs(3)) == 2, "conformal 4-point term 2 S3 (T03): constant source 2")

# ------------------------------------------------------------------------------------------------------- A4
print("\nA4. Exact massive mode: coefficient of ln a for a constant source (derived operator) ")
mp.mp.dps = 30


def u_nu(nu, ev, kv):
    """Bunch-Davies rescaled mode with mass term: sqrt(pi)/2 e^{i(nu+1/2)pi/2} sqrt(-eta) H^(1)_nu(-k eta)"""
    return mp.sqrt(mp.pi)/2*mp.expj((nu + mp.mpf(1)/2)*mp.pi/2)*mp.sqrt(-ev)*mp.hankel1(nu, -kv*ev)


kv = mp.mpf(1)
check(abs(u_nu(mp.mpf(1)/2, mp.mpf(-3), kv) - mp.expj(3*kv)/mp.sqrt(2*kv)) < 1e-25,
      "nu = 1/2 reproduces u0 = e^{-ik eta}/sqrt(2k) (C (23))")
for a1, a2 in ((mp.mpf(10)**3, mp.mpf(10)**6), (mp.mpf(10)**5, mp.mpf(10)**8)):
    # u~ ~ a^(nu - 1/2): d/d(m^2) ln|u(a2)/u(a1)| with nu = sqrt(1/4 - m^2), dnu/dm^2 = -1 at m = 0
    f = lambda nu: mp.log(abs(u_nu(nu, -1/a2, kv)/u_nu(nu, -1/a1, kv)))
    dlog_dnu = mp.diff(f, mp.mpf(1)/2)
    slope = -dlog_dnu/mp.log(a2/a1)          # d ln u~/d m^2 per unit ln a  -> -1
    print(f"    a1 = {mp.nstr(a1, 3)}, a2 = {mp.nstr(a2, 3)}: d ln|u~|/d(m^2/H^2) per unit ln a = {mp.nstr(slope, 12)}")
    check(abs(slope + 1) < 1e-2, "  -> -1: a source +kappa^2 d H^4 (m^2 = -kappa^2 d H^4) gives u~1 = d H^2 ln a, coefficient 1")
lam = sp.Symbol('lam')
m2 = sp.Symbol('m2')
for c, expect in ((1, -m2), (3, -m2/3)):
    roots = sp.solve(lam**2 + c*lam + m2, lam)
    r_up = [r for r in roots if sp.limit(r, m2, 0) == 0][0]
    lead = sp.series(r_up, m2, 0, 2).removeO()
    check(sp.simplify(lead - expect) == 0, f"exponent of the non-decaying mode for operator d_t^2 + {c}H d_t + m^2: {lead}")

# ------------------------------------------------------------------------------------------------------- A5
print("\nA5. Final corrected late-time result (ledger pairings; units u~0 H^4/(4pi)^2 for the source)")
pair = [('kinetic', 'rep R', R(265, 6), R(-265, 6)), ('kinetic', 'canonical', R(-5, 2), R(5, 2)),
        ('cross', 'canonical', R(-5, 3), 0), ('cross', 'R3', R(-5, 3), 0), ('cross', 'R2', R(-917, 72), R(797, 72)),
        ('Paper A', 'V5', R(-47, 20), R(161, 60)), ('Paper A', 'V5b', R(337, 180), R(-277, 180))]
print(f"    {'sector':9s} {'booking':10s} {'local d3':>10s} {'table (54) const':>17s} {'sum':>7s}")
sums = {}
for sec, rep, d3, tc in pair:
    s = d3 + tc
    sums.setdefault(sec, set()).add(s)
    print(f"    {sec:9s} {rep:10s} {str(d3):>10s} {str(tc):>17s} {str(s):>7s}")
for sec, v in sums.items():
    check(len(v) == 1, f"{sec}: booking independent sum {v}")
check(sums['kinetic'] == {0}, "kinetic sum 0 (rescaled kinetic vertex is shift symmetric in phi~)")
reg = list(sums['kinetic'])[0] + list(sums['cross'])[0] + list(sums['Paper A'])[0] + 2
check(reg == R(2, 3), f"regulated constant source (c3 = 0): 0 + (-5/3) + 1/3 + 2 = {reg}")
d3_T28 = R(-47, 20) + R(265, 6) + R(-5, 3)
check(d3_T28 == R(803, 20), f"T28 finite d3 (R3 + A V5 + kinetic R) = {d3_T28} = 803/20")
c3s, Dc3, G, Hs, kap2 = sp.symbols('c3 Delta_c3 G H kappa2', positive=True)
S_tot = 16*sp.pi**2*c3s + reg
S_T28 = sp.expand(S_tot.subs(c3s, Dc3 - d3_T28/(16*sp.pi**2)))
check(sp.simplify(S_T28 - (16*sp.pi**2*Dc3 - R(2369, 60))) == 0, f"T28 bookkeeping: S_tot = (4pi)^2 Dc3 - 2369/60")
coef_u = kap2*Hs**2/(16*sp.pi**2)*S_tot              # coefficient of ln a in u~/u~0, derived operator
print(f"    u~ -> u~0(0,k) [1 + ({coef_u}) ln a] + const + falling      (derived operator)")
coef_G = sp.simplify(coef_u.subs(kap2, 16*sp.pi*G))
print(f"       = u~0(0,k) [1 + ({sp.factor(coef_G)}) ln a]   with kappa^2 = 16 pi G")
check(sp.simplify(coef_G - G*Hs**2/sp.pi*(16*sp.pi**2*c3s + R(2, 3))) == 0,
      "u_CC = u~/a -> (1/sqrt(2k)) {1/a + (G H^2/pi)(16 pi^2 c3 + 2/3) ln(a)/a + O(G H^2/a)}  (C.58'')")
c0 = sp.simplify(coef_G.subs(c3s, 0))
check(sp.simplify(c0 - 2*G*Hs**2/(3*sp.pi)) == 0, f"c3 = 0: u~/u~0 = 1 + ({c0}) ln a; delta m^2 = -{sp.simplify(c0*Hs**2)}")
c3_nomass = sp.solve(16*sp.pi**2*sp.Symbol('x') + reg, sp.Symbol('x'))[0]
check(sp.simplify(c3_nomass + 1/(24*sp.pi**2)) == 0, f"no induced mass: c3 = {c3_nomass}; then no ln a at all")
print("    printed operator (c = 3) would give 1/3 of the ln a coefficient (A2, A4); C (44) uses coefficient 1.")
print("    There is no a ln a or a term from any local structure (A2) and none from the corrected nonlocal")
print("    source in any representation (check_G12b B5, check_G12c).")

print("\nG12a: ALL CHECKS PASSED" if ok else "\nG12a: SOME CHECKS FAILED")
