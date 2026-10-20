"""check_G12b_fullk_source.py -- G12 part B: the corrected nonlocal source EXACTLY in k (flat representation),
re-derived by the E-route, and its relation to the corrected tables under C (54) for ALL a.

Purpose
    B0  conversion of the ledger kernel (y form, G02-G04, G11) to conformal coordinates (polynomial x flat);
    B1  Lam(D,k) in closed form (Si, Ci) against its definition; (d_D^2 + k^2) Lam = 2cos(kD)/D;
        the retarded Fourier transform checked by an independent route: analytic continuation in the power
        of s with Bessel functions (B(-1), d_lam B at -1, B(-2));
    B2  the E-route: the convolution integrals E_m drop out of P^2 J[U], P^3 J[eta'U], P^3 J[eta'^2 U]
        (= P U = P^2(eta U) = P^3(eta^2 U) = 0); S(eta,k) is a function of eta, Lam(1+eta), Lam'(1+eta) and
        elementary functions only, hence R_nl = (eta^2/16) S = O(1/a^2) for EVERY k;
    B3  numerical check of the E-route formulas by direct quadrature of J and numerical differentiation;
    B4  c2(k) = lim a^2 R_nl against the T33 reference values (k = 0.3, 1, 3, 10) and the k -> 0 limits
        against T31/G10's falling terms (-9/a^2 kinetic, +2/a^2 cross);
    B5  k = 0 (= C (54)): exact all-a closed forms; comparison with T33's hand formula; and, NEW, with the
        exact all-a (54) sources of the seven corrected tables (G10 route-L engine, copied unchanged):
        table(a) - flat(a) must be a constant for all a > 1 (pure contact term), equal to the table's (54)
        constant.
Equations: C (23), (26)-(27), (47), (52)-(55); ledger kernel (T28 (8), G03, G04, G11); T29-4; T33 (1)-(3).
Method: sympy (E-route, exact k = 0 forms), mpmath (30 digits; quadrature; mp.diffs for B3).
Expected result: all checks pass; 'G12b: ALL CHECKS PASSED'.
Runtime: about 1-2 min.
"""
import sympy as sp
import mpmath as mp
import g12_flat as F

R = sp.Rational
ok = True


def check(cond, msg):
    global ok
    print(('  [ok]   ' if cond else '  [FAIL] ') + msg)
    ok = ok and bool(cond)


mp.mp.dps = 30
M = mp.mpf

# ------------------------------------------------------------------------------------------------------- B0
print("B0. Ledger kernel in conformal coordinates (H = 1): y = aa' s, aa' = 1/(eta eta'), a - a' = aa'(eta - eta')")
e1, e2, s = sp.symbols('eta etap s')
a1, a2 = -1/e1, -1/e2
y = a1*a2*s
kin = -(384*(a1*a2)**3/y**3 + 1920*(a1*a2)**2*(a1 - a2)**2/y**4)           # G03 / T24 (1), units kappa^2 H^8/(4pi)^4
crs = -R(1, 12)*1536*(a1*a2)**3*(y + 4)/y**4                                # G04 / T26 (1), kappa kappa~ -> kappa^2/12
for name, ker, (c3, c4p, c4d) in (('kinetic', kin, F.KERNEL['kinetic']), ('cross', crs, F.KERNEL['cross'])):
    poly = -(c3/s**3 + c4p*e1*e2/s**4 + c4d*(e1 - e2)**2/s**4)
    check(sp.simplify(ker - poly) == 0, f"{name}: kernel = -(kappa^2 H^2/(4pi)^4)[{c3}/s^3 + {c4p} eta eta'/s^4 + {c4d} Deta^2/s^4]")
print("    CC-CC part: 0 at x != x' (G02, T08-1); weights nu = (-1/36 moot, 1, 1/12) (G11)")

# ------------------------------------------------------------------------------------------------------- B1
print("\nB1. Lam(D,k) and the retarded Fourier transform")
mu = M(1)/2
for Dv, kv in ((M('0.5'), M(1)), (M(1), M('0.3')), (M('0.8'), M(3)), (M(1), M(10))):
    d1 = F.Lam_closed(Dv, kv) - F.Lam_quad(Dv, kv)
    d2 = F.LamP_closed(Dv, kv) - mp.diff(lambda x: F.Lam_closed(x, kv), Dv)
    d3 = mp.diff(lambda x: F.Lam_closed(x, kv), Dv, 2) + kv**2*F.Lam_closed(Dv, kv) - 2*mp.cos(kv*Dv)/Dv
    b1 = F.B_bessel(-1, Dv, kv) - 4*mp.pi**2*mp.sin(kv*Dv)/kv
    b2 = mp.diff(lambda lm: mu**(2*lm + 2)*F.B_bessel(lm, Dv, kv), -1) - 4*mp.pi**2*F.Lam_closed(Dv, kv)
    b3 = F.B_bessel(-2, Dv, kv) - 2*mp.pi**2*mp.cos(kv*Dv)/Dv
    mx = max(abs(d1), abs(d2), abs(d3), abs(b1), abs(b2), abs(b3))
    print(f"    D = {mp.nstr(Dv, 3)}, k = {mp.nstr(kv, 3)}: closed-quad {mp.nstr(d1, 2)}, Lam' {mp.nstr(d2, 2)}, "
          f"P Lam - 2cos/D {mp.nstr(d3, 2)}, Bessel: B(-1) {mp.nstr(b1, 2)}, dB(-1) {mp.nstr(b2, 2)}, B(-2) {mp.nstr(b3, 2)}")
    check(mx < 1e-20, "Lam closed form, Lam', P Lam = 2cos(kD)/D, and FT_ret[ln(mu^2 s)/s] = 4pi^2 Lam (Bessel route)")
Dk0 = sp.Symbol('D', positive=True)
lam0 = Dk0*(F.ell + 2*sp.log(Dk0) - 2)
check(sp.simplify(sp.diff(lam0, Dk0, 2) - 2/Dk0) == 0, "k = 0: Lam = D(ln(4mu^2 D^2) - 2), Lam'' = 2/D")

# ------------------------------------------------------------------------------------------------------- B2
print("\nB2. E-route (the E_m drop out; asserted inside g12_flat.PnJ)")
pj1 = F.PnJ(0, 1)
check(sp.simplify(pj1 - (F.L1 - sp.I*F.k*F.L0)*sp.exp(sp.I*F.k*F.T)) == 0,
      "e^{ik eta} P J[U] = e^{ikT}(Lam'(T) - ik Lam(T)): P J[U] = e^{-ik eta_i}(Lam' - ik Lam)(T), a boundary term")
for (j, n) in ((0, 2), (1, 2), (1, 3), (0, 3), (2, 3)):
    F.PnJ(j, n)
print("    P^2 J[U], P^2 J[eta'U], P^3 J[eta'U], P^3 J[U], P^3 J[eta'^2 U]: no E_m left (boundary terms only)")
for sec in ('kinetic', 'cross', 'total'):
    S = F.S_expr(sec)
    sing = [sp.limit(sp.simplify(S.subs({F.L0: 0, F.L1: 0})), F.eta, 0) is sp.zoo]
    check(not S.has(*F.E) and not any(sing), f"{sec}: S(eta,k) free of E_m and regular at eta = 0 (only singular at T = 1 + eta = 0)")
check(sp.simplify(F.S_expr('kinetic') + F.S_expr('cross') - F.S_expr('total')) == 0, "kinetic + cross = total")

# ------------------------------------------------------------------------------------------------------- B3
print("\nB3. Numerical check: P^n J by direct quadrature + numerical differentiation (no E-route, no P Lam identity)")
mp.mp.dps = 25


def PnJ_numeric(j, n, ev, kv):
    f = lambda x: F.J_quad(j, x, kv)
    ds = list(mp.diffs(f, ev, 2*n))
    if n == 1:
        return ds[2] + kv**2*ds[0]
    if n == 2:
        return ds[4] + 2*kv**2*ds[2] + kv**4*ds[0]
    return ds[6] + 3*kv**2*ds[4] + 3*kv**4*ds[2] + kv**6*ds[0]


for (ev, kv) in ((M('-0.5'), M(1)), (M('-0.2'), M(3))):
    Tv = ev + 1
    for (j, n) in ((0, 1), (1, 2), (2, 3)):
        num = PnJ_numeric(j, n, ev, kv)
        fana = sp.lambdify((F.eta, F.k, F.L0, F.L1), sp.exp(-sp.I*F.k*F.eta)*F.PnJ(j, n), 'mpmath')
        ana = fana(ev, kv, F.Lam_closed(Tv, kv), F.LamP_closed(Tv, kv))
        rel = abs(num - ana)/abs(ana)
        print(f"    eta = {mp.nstr(ev, 3)}, k = {mp.nstr(kv, 3)}: P^{n} J[eta'^{j} U] numeric = {mp.nstr(num, 12)}, "
              f"E-route = {mp.nstr(ana, 12)}, rel. diff = {mp.nstr(rel, 2)}")
        check(rel < 1e-12, "  agreement")
mp.mp.dps = 30

# ------------------------------------------------------------------------------------------------------- B4
print("\nB4. Late time: R_nl = c2(k)/a^2 + O(a^-3); comparison with T33 and with T31/G10 (k -> 0)")
T33_REF = {M('0.3'): mp.mpc('-5.6737773155412', '-4.34090662120626'), M(1): mp.mpc('9.69342401134806', '-18.2096058779034'),
           M(3): mp.mpc('170.305861007751', '-84.1329855639266'), M(10): mp.mpc('2509.33577158874', '-847.316158899267')}
for kv, ref in T33_REF.items():
    c2 = F.S_num('total', 0, kv)/16
    r4 = F.R_nl_num('total', 10**4, kv)*10**8
    print(f"    k = {mp.nstr(kv, 3)}: c2 = {mp.nstr(c2, 15)}   T33 reference {mp.nstr(ref, 15)}   a^2 R_nl(a = 1e4) = {mp.nstr(r4, 12)}")
    check(abs(c2 - ref) < 1e-11*abs(ref), "  c2(k) equals T33's value (independent route)")
    check(abs(r4 - c2) < 1e-2*abs(c2), "  a^2 R_nl -> c2 (no a^0, a^-1, ln a terms)")
c2sym = {sec: sp.simplify(F.S_expr(sec).subs(F.eta, 0)/16) for sec in ('kinetic', 'cross', 'total')}
for sec, val in (('kinetic', -9), ('cross', 2), ('total', -7)):
    lim = sp.limit(c2sym[sec].subs({F.L0: F.ell - 2 + 0*F.k, F.L1: F.ell}), F.k, 0)
    print(f"    {sec}: c2(k) = {c2sym[sec]}")
    check(lim == val, f"  k -> 0: c2 = {lim}  (T31/G10 falling term of the tables under (54): {val}/a^2, representation independent)")

# ------------------------------------------------------------------------------------------------------- B5
print("\nB5. k = 0 (= the simplification C (54)): all a")
a = sp.Symbol('a', positive=True)
flat = {}
for sec in ('kinetic', 'cross', 'total'):
    S0 = F.S_k0_exact(sec)
    check(not S0.has(F.ell), f"{sec}: S(eta,0) independent of mu")
    flat[sec] = sp.factor(sp.simplify((F.eta**2*S0/16).subs(F.eta, -1/a)))
    print(f"    {sec}: R_nl^(54)(a) = {flat[sec]}")
check(sp.simplify(flat['kinetic'] + 9/(a - 1)**2) == 0, "kinetic: -9/(a-1)^2 exactly")
check(sp.simplify(flat['cross'] - 2*(3*a**2 - 10*a + 4)/(3*(a - 1)**4)) == 0, "cross: 2(3a^2 - 10a + 4)/(3(a-1)^4) exactly")
Dd = 1 + F.eta
hand = 88/Dd**2 - 80/Dd**3 - 120/Dd**4 - F.eta*(208/Dd**4 + R(208, 3)/Dd**3) - 120*F.eta**2/Dd**4
check(sp.simplify(F.S_k0_exact('total') - hand) == 0, "total S(eta,0) equals T33's hand formula")
check(sp.limit(a**2*flat['total'], a, sp.oo) == -7, "large a: -7/a^2 (kinetic -9, cross +2)")
print("    singular at the initial time a = 1 like (a-1)^-4 (sharp initial surface; cf. G10 remark)")

print("\n    Comparison with the seven corrected tables: exact all-a (54) sources from G10's route-L engine (copy)")
import g10_engine_copy as G
import g10_corrected_copy as C
ga = G.a
PK = {3: [(3, 3)], 22: [(4, 2), (2, 4)]}
_SE = {}


def Sx(K, f):
    if (K, f) not in _SE:
        _SE[(K, f)] = G.S_exact(K, f)
    return _SE[(K, f)]


def DopN(e, N):
    for _ in range(N):
        e = G.Dop(e)
    return e


def table_exact(rows, nu):
    tot = 0
    for (_, p, N, coef) in rows:
        for f, c in coef.items():
            if f in ('L', 'W') and c != 0:
                for pp, K in PK[p]:
                    tot += c*ga**(pp - 2)*DopN(Sx(K, f), N)
    c22 = sum(r[3].get('W2', 0) for r in rows if r[1] == 22)
    c33 = sum(r[3].get('W2', 0) for r in rows if r[1] == 3)
    if c22 or c33:
        assert c33 == -2*c22
        tot += c22*G.pair_W2_exact()
    return nu*tot


EXPECT = {('I', 'V5'): R(161, 60), ('I', 'V5b'): R(-277, 180), ('II', 'R'): R(-265, 6), ('II', 'canonical'): R(5, 2),
          ('III', 'canonical'): 0, ('III', 'R3'): 0, ('III', 'R2'): R(797, 72)}
SECTOR = {'I': None, 'II': 'kinetic', 'III': 'cross'}
AVALS = ['1.1', '1.25', '1.5', '2', '3', '7', '50', '1000', '100000']
mp.mp.dps = 40
for (tab, rep), cst in EXPECT.items():
    rows = {'I': C.TABLE_I, 'II': C.TABLE_II, 'III': C.TABLE_III}[tab][rep]
    te = table_exact(rows, C.NU[tab])
    fl = flat[SECTOR[tab]].subs(a, ga) if SECTOR[tab] else 0
    diff = sp.lambdify(ga, te - fl - cst, 'mpmath')
    tabv = sp.lambdify(ga, te, 'mpmath')
    worst = max(abs(diff(mp.mpf(x)))/max(1, abs(tabv(mp.mpf(x)))) for x in AVALS)
    print(f"    Table {tab}' {rep:9s}: max_a |table(a) - flat(a) - ({cst})| / max(1,|table|) = {mp.nstr(worst, 3)}   "
          f"(a = 1.1 ... 1e5; table(1.1) = {mp.nstr(tabv(mp.mpf('1.1')), 8)})")
    check(worst < 1e-25, f"  table(a) = flat(a) + {cst} for all a: the representation difference is a pure contact constant")
mp.mp.dps = 30
print("    => every corrected representation has the complete (54) source  const + R_nl^flat(a)  for all a; the")
print("       constant plus the paired local d3 gives the booking-independent sums of check_G12a (A5).")

print("\nG12b: ALL CHECKS PASSED" if ok else "\nG12b: SOME CHECKS FAILED")
