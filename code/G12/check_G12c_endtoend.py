"""check_G12c_endtoend.py -- G12 part C: end-to-end late-time solution of the corrected one-loop mode equation.

Purpose
    Solve the corrected mode equation with the COMPLETE corrected source and read off the late-time u~1:
    C1  within C (54): source  S_tot + r(a),  r(a) = -(21a^2 - 34a + 19)/(3(a-1)^4)  (exact for all a and for
        every representation of the corrected tables, check_G12b B5), with the derived operator (c = 1,
        ledger T29-1) and the printed operator of C (27) (c = 3); exact solution with data at a0 > 1;
    C2  with the full k dependence (no (54)): conformal-time equation C (26) with the retarded Green function
        sin(k(eta - eta'))/k, nonlocal source R_nl(eta,k) of the flat representation (g12_flat, E-route) and the
        paired local constant S_tot e^{-ik eta}; k = 0.3, 1, 3; two initial times; and a k -> 0 consistency
        check against C1.
    The paired local constant is S_tot = (4 pi)^2 c3 + 2/3 (ledger pairing, check_G12a A5); c3 is arbitrary.
Units: source in kappa^2 u0(0,k) H^4/(4pi)^2, u~1 in kappa^2 u0(0,k) H^2/(4pi)^2; H = 1; eta = -1/a; eta_i = -1.
Expected result: u~1 -> S_tot ln a + C (derived; S_tot/3 printed operator) at every k; the nonlocal part alone
tends to a constant (no a ln a, a, ln^2 a, ln a); only the constant depends on the initial time (it diverges
like -(2/3)(a0-1)^-3 as a0 -> 1: sharp initial surface).  Ends with 'G12c: ALL CHECKS PASSED'.
Runtime: about 1 min.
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


# ------------------------------------------------------------------------------------------------------- C1
print("C1. Within C (54): (theta^2 + c theta) P = S_tot + r(a), theta = a d/da, zero data at a = a0")
a, ap, b = sp.symbols('a a_p b', positive=True)          # a0 = 1 + b > 1
a0 = 1 + b
r = -(21*ap**2 - 34*ap + 19)/(3*(ap - 1)**4)
for c in (1, 3):
    # P(a) = (1/c) int_{a0}^{a} [1 - (a'/a)^c] src(a') da'/a' = (1/c)[F1]_{a0}^{a} - (1/c) a^-c [F2]_{a0}^{a}
    F1 = sp.integrate(sp.apart(r/ap, ap), ap)
    F2 = sp.integrate(sp.apart(ap**(c - 1)*r, ap), ap)
    Pr = (F1 - F1.subs(ap, a0))/c - a**(-c)*(F2 - F2.subs(ap, a0))/c
    Pr = Pr.subs(ap, a)
    Pc = (sp.log(a/a0) - (1 - (a0/a)**c)/c)/c                                   # unit constant source
    coef_ln_c = sp.limit(sp.diff(Pc, a)*a, a, sp.oo)
    coef_ln_r = sp.limit(sp.expand(sp.diff(Pr, a)*a), a, sp.oo)
    lim_r = sp.simplify(sp.limit(Pr, a, sp.oo))
    print(f"    c = {c}: unit constant source -> P = {Pc};  d P/d ln a -> {coef_ln_c}")
    print(f"           nonlocal r(a): d P_r/d ln a -> {coef_ln_r};  P_r(a -> oo) = {lim_r}")
    check(coef_ln_c == R(1, c), f"  c = {c}: constant source S -> (S/{c}) ln a")
    check(coef_ln_r == 0, f"  c = {c}: the corrected nonlocal source gives no growing term (P_r -> constant)")
    if c == 1:
        lead = sp.limit(lim_r*b**3, b, 0)
        check(lead == R(-2, 3), f"  P_r(oo) ~ ({lead})/(a0-1)^3 as a0 -> 1: the constant is not defined for data at eta_i")
        Pr1 = Pr
print("    Hence within (54):  u~1 -> S_tot ln a + C(a0) + O(1/a)  (derived),  (S_tot/3) ln a + C (printed operator);")
print("    S_tot = (4pi)^2 c3 + 2/3; no a ln a, no a. With c3 = -1/(24 pi^2) there is no growth at all.")

# ------------------------------------------------------------------------------------------------------- C2
print("\nC2. Full k dependence: u~1(eta)/u0(0,k) = int_{eta0}^{eta} d eta' [sin(k(eta-eta'))/k] R(eta')/eta'^2")
print("    R = R_nl(eta',k) [flat representation, exact] + S_tot e^{-ik eta'} [paired local constant]")
mp.mp.dps = 25


def N_part(ev, kv, e0):
    """nonlocal part: int sin(k(eta - eta'))/k * S(eta',k)/16"""
    f = lambda x: mp.sin(kv*(ev - x))/kv*F.S_num('total', x, kv)/16
    pts = [e0, e0 + (ev - e0)/8, e0 + (ev - e0)/2, ev] if ev - e0 > 0 else [e0, ev]
    return mp.quad(f, pts)


def L_part(ev, kv, e0):
    """unit local constant: int sin(k(eta - eta')) e^{-ik eta'}/(k eta'^2), eta' = -e^{-tau}"""
    t0, t1 = -mp.log(-e0), -mp.log(-ev)
    f = lambda tau: mp.exp(tau)*mp.sin(kv*(ev + mp.exp(-tau)))/kv*mp.expj(kv*mp.exp(-tau))
    pts = mp.linspace(t0, t1, 6)
    return mp.quad(f, pts)


AV = [mp.mpf(10)**n for n in (2, 3, 4, 5, 6)]


def fit_lna(vals, avs):
    """exact fit  f(a) = g ln a + C + c1/a + c2 ln a/a + c3/a^2  through the five points; returns (g, C)"""
    A = mp.matrix([[mp.log(x), 1, 1/x, mp.log(x)/x, 1/x**2] for x in avs])
    sol = mp.lu_solve(A, mp.matrix(vals))
    return sol[0], sol[1]


results = {}
for kv in (mp.mpf('0.3'), mp.mpf(1), mp.mpf(3)):
    for e0 in (mp.mpf('-0.8'), mp.mpf('-0.6')):
        Ns = [N_part(-1/av, kv, e0) for av in AV]
        Ls = [L_part(-1/av, kv, e0) for av in AV]
        dN = [Ns[i + 1] - Ns[i] for i in range(len(Ns) - 1)]
        gN, CN = fit_lna(Ns, AV)
        gL, CL = fit_lna(Ls, AV)
        results[(kv, e0)] = (Ns, Ls, CN)
        print(f"    k = {mp.nstr(kv, 2)}, a0 = {mp.nstr(-1/e0, 4)}: nonlocal N(a = 1e2..1e6) = " + ", ".join(mp.nstr(x, 8) for x in Ns))
        print(f"         decade differences of N: " + ", ".join(mp.nstr(abs(d), 3) for d in dN)
              + "  (shrink x10 per decade: 1/a approach)")
        print(f"         fit g ln a + C + (c1 + c2 ln a)/a + c3/a^2:  nonlocal g = {mp.nstr(gN, 3)}, C = {mp.nstr(CN, 10)};"
              f"  unit local constant g = {mp.nstr(gL, 12)}")
        check(abs(gN) < 1e-6 and all(abs(dN[i + 1]/dN[i]) < 0.2 for i in range(len(dN) - 1)),
              "  nonlocal part -> constant + O(1/a): no a ln a, a, ln^2 a or ln a at finite k")
        check(abs(gL - 1) < 1e-6, "  unit local constant -> exactly 1 x ln a, k independent: u~1 -> S_tot ln a + C(k, a0)")
    # initial-time dependence: only the constant changes
    Cb, Ca = results[(kv, mp.mpf('-0.8'))][2], results[(kv, mp.mpf('-0.6'))][2]
    print(f"    k = {mp.nstr(kv, 2)}: constant C(a0 = 1.25) - C(a0 = 1.67) = {mp.nstr(Cb - Ca, 10)}  (growth coefficient 0 in both)")

print("\n    k -> 0 consistency: full-k nonlocal part against the exact (54) solution of C1 (c = 1), a0 = 5/4")
for av in (mp.mpf(10), mp.mpf(1000)):
    e0 = mp.mpf('-0.8')
    P54 = mp.mpf(str(sp.N(Pr1.subs({b: sp.Rational(1, 4), a: sp.Integer(int(av))}), 20)))
    devs = []
    for kv in (mp.mpf('1e-3'), mp.mpf('1e-4')):
        Nk = N_part(-1/av, kv, e0)
        devs.append(abs(Nk - P54))
        print(f"    a = {mp.nstr(av, 4)}, k = {mp.nstr(kv, 2)}: N = {mp.nstr(Nk, 12)},  P_r^(54) = {mp.nstr(P54, 12)},  |diff| = {mp.nstr(devs[-1], 3)}")
    check(devs[1] < 0.2*devs[0] and devs[0] < 2e-3*abs(P54), "  full-k result -> (54) result linearly in k")

print("\n    => with the full k dependence the late-time u~1 has the same secular term S_tot ln a as under (54);")
print("       the nonlocal part contributes only a k- and a0-dependent constant and falling terms.")
print("\nG12c: ALL CHECKS PASSED" if ok else "\nG12c: SOME CHECKS FAILED")
