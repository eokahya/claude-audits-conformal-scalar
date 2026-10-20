"""check_G12d_printed_erratum.py -- G12 part D: how the printed late-time results fare, and the Erratum.

Purpose
    D1  printed late-time rules C (28)-(33) against exact particular solutions (printed operator c = 3,
        derived operator c = 1);
    D2  C (56) = Erratum (6) from its own inputs (printed Totals of Tables VIII-X, weights 1, 1, 1/12) and the
        variants that locate each discrepancy (outer sign; rule (31); operator; Totals; 2017 weight 1/144);
    D3  C (58) = Erratum (7) from (56)/a and (44)/a with kappa^2 = 16 pi G;
    D4  C (44) from its own inputs (the local terms of the printed C (43)), with both operators;
    D5  the corrected late-time result (ledger baseline; check_G12a-c) and the comparison table;
    D6  the late-time claims (dominance, secular growth, breakdown time) printed versus corrected;
    D7  Erratum items 1-5: the supporting checks (d_i drop out of the renormalized (43); Table III weight)
        and the classification table.
Inputs: G12's own transcription of C v3 pp. 5-8, 14-15 and Erratum p. 1 (150-dpi renders, read for G12);
    the step Totals from the printed inputs (T31 corrected outputs (8), confirmed by G10); ledger values.
Method: exact rational arithmetic (sympy); g12_local for the local responses.
Expected result: all checks pass; 'G12d: ALL CHECKS PASSED'.
Runtime: about 5 s.
"""
import sympy as sp
import mpmath as mp
import g12_local as L

R = sp.Rational
pi = sp.pi
La = L.La
ok = True


def check(cond, msg):
    global ok
    print(('  [ok]   ' if cond else '  [FAIL] ') + msg)
    ok = ok and bool(cond)


# ---------------------------------------------------------------- printed items (G12 transcription, C v3 = Erratum)
PRINTED = {
    'rules': {  # source -> (coefficients of the growing/log terms of u~1 times H^2), C (28)-(33)
        'a': {'a': R(1, 4)}, '1': {'La': R(1, 3)}, '1/a': {'1/a': R(-1, 2)},
        'a La': {'a La': R(1, 4), 'a': R(-1, 4)}, 'La': {'La^2': R(1, 6), 'La': R(-1, 9)},
        'La/a': {'La/a': R(-1, 2), '1/a': R(-1, 4)}},
    'Totals': {'VIII': (R(-1, 40), R(9, 80)), 'IX': (R(-2, 3), R(51, 2)), 'X': (-352, 1834)},   # a[A ln a + B]
    'C56': {'outer': -1, 'b1': R(-3603, 2**9*15), 'b2': R(50033, 2**10*15)},   # 1 + outer (k^2H^2/pi^2)[b1 a La + b2 a]
    'C58': {'c1': R(3603, 2**5*15), 'c2': R(50033, 2**6*15), 'local': -1},     # GH^2[c1/pi La - c2/pi - (Dc4 - 3/4) La/a]
    'C44': {'outer': -1, 'const': R(-3, 4)},                                   # 1 - (k^2H^2/2^4pi^2)(Dc4 - 3/4) La
    'E6_equals_C56': True, 'E7_equals_C58': True,                              # read from the renders
}
STEP_TOTALS = {'VIII': (R(-1, 40), R(9, 80)), 'IX': (0, R(11, 2)), 'X': (0, 192)}  # T31 (8)/G10: from printed inputs, X raw

a = sp.Symbol('a', positive=True)


def particular(src, c):
    """exact particular solution of (theta^2 + c theta) P = src for src in {a, 1, 1/a, a ln a, ln a, ln a/a};
    ansatz a^n x (polynomial in ln a), with one extra power of ln a when a^n is a homogeneous solution"""
    th = lambda e: sp.expand(a*sp.diff(e, a))
    lg = sp.log(a)
    n, m = {'a': (1, 0), '1': (0, 0), '1/a': (-1, 0), 'a La': (1, 1), 'La': (0, 1), 'La/a': (-1, 1)}[src]
    s_ = a**n*lg**m
    res = 1 if (n == 0 or n == -c) else 0                     # resonance: homogeneous solutions 1 and a^-c
    basis = [a**n*lg**j for j in range(m + res, -1, -1)]
    if res:
        basis = basis[:-1]                                     # a^n itself is homogeneous: drop it
    cs = sp.symbols(f'q0:{len(basis)}')
    P = sum(ci*bi for ci, bi in zip(cs, basis))
    eq = sp.expand((th(th(P)) + c*th(P) - s_)/a**n)
    eq = sp.expand(eq.subs(lg, La))
    sol = sp.solve([eq.coeff(La, j) for j in range(m + res + 1)], cs, dict=True)[0]
    return {str(bi).replace('log(a)', 'La'): sol[ci] for ci, bi in zip(cs, basis) if sol[ci] != 0}


# ------------------------------------------------------------------------------------------------------- D1
print("D1. Late-time rules (28)-(33): printed versus exact (theta^2 + c theta) P = src")
keymap = {'a': 'a', 'La': 'La', '1/a': '1/a', 'a*La': 'a La', 'La**2': 'La^2', 'La/a': 'La/a', 'La**2/a': 'La^2/a'}
for src, pr in PRINTED['rules'].items():
    e3 = {keymap[k]: v for k, v in particular(src, 3).items()}
    e1 = {keymap[k]: v for k, v in particular(src, 1).items()}
    same = all(e3.get(k, 0) == v for k, v in pr.items()) and all(pr.get(k, 0) == v for k, v in e3.items())
    print(f"    src {src:5s}: printed {pr}   exact c=3 {e3}   exact c=1 (derived) {e1}")
    if src == 'a La':
        check(not same and e3['a'] == R(-5, 16), "  (31) is wrong even for the printed operator: -5/16, not -1/4 (T29-2)")
    else:
        check(same, f"  ({ {'a': 28, '1': 29, '1/a': 30, 'La': 32, 'La/a': 33}[src] }) exact for the printed operator")

# ------------------------------------------------------------------------------------------------------- D2
print("\nD2. C (56) = Erratum (6) from its own inputs.  Convention: u~ = u~0 {1 + s (kappa^2H^2/pi^2)[b1 a ln a + b2 a]}")
print("    RHS(27) = (u~0 H^4/(4pi)^2)[A a ln a + B a], A, B from the Totals (ratio +1 to the captions: T32-1, G11 (c6))")


def AB(tot, w):
    A = sum(w[t]*tot[t][0] for t in tot)
    B = sum(w[t]*tot[t][1] for t in tot)
    return A, B


def bracket(A, B, rule):
    """b1, b2 in units kappa^2 H^2/pi^2 (u~1 = (H^2/(4pi)^2)[alpha a La + beta a]; (4pi)^2 = 16 pi^2)"""
    if rule == 'printed':      # (28) + (31)
        al, be = A/4, B/4 - A/4
    elif rule == 'exact c=3':
        al, be = A/4, (B - R(5, 4)*A)/4
    else:                      # derived operator c = 1
        al, be = A/2, (B - R(3, 2)*A)/2
    return sp.nsimplify(al/16), sp.nsimplify(be/16)


W = {'VIII': 1, 'IX': 1, 'X': R(1, 12)}
A, B = AB(PRINTED['Totals'], W)
check((A, B) == (R(-1201, 40), R(42827, 240)), f"printed Totals with weights (1, 1, 1/12): A = {A}, B = {B}")
rows = []
b = bracket(A, B, 'printed')
rows.append(('printed Totals, (1,1,1/12), rules (28)+(31) [the paper\'s step]', +1, b))
check(b == (PRINTED['C56']['b1'], PRINTED['C56']['b2']),
      f"bracket reproduced exactly: [{b[0]}, {b[1]}] = [-3603/(2^9 15), 50033/(2^10 15)]")
check(PRINTED['C56']['outer'] == -1, "but the definition-sign chain gives outer sign +1; C (56) = (E6) prints -1 (T32-1, G11)")
A144, B144 = AB(PRINTED['Totals'], {'VIII': 1, 'IX': 1, 'X': R(1, 144)})
b144 = bracket(A144, B144, 'printed')
rows.append(('printed Totals, 2017 weight 1/144 for Table X', +1, b144))
check(b144 == (R(-1129, 23040), R(29869, 46080)), f"2017 weight 1/144: [{b144[0]}, {b144[1]}] (T32-3: not the printed (56))")
rows.append(('printed Totals, exact rule for the printed operator (T29-2)', +1, bracket(A, B, 'exact c=3')))
bd = bracket(A, B, 'derived')
rows.append(('printed Totals, derived operator (T29-1)', +1, bd))
check(bd == (R(-3603, 2**8*15), R(13409, 2**7*15)), f"derived operator: [{bd[0]}, {bd[1]}]")
As, Bs = AB(STEP_TOTALS, W)
bs = bracket(As, Bs, 'printed')
bsd = bracket(As, Bs, 'derived')
rows.append(('step Totals from the printed inputs (T31/G10), rules (28)+(31)', +1, bs))
rows.append(('step Totals from the printed inputs, derived operator', +1, bsd))
check(bs == (R(-1, 2560), R(1731, 5120)) and bsd == (R(-1, 1280), R(433, 640)),
      f"step Totals A = {As}, B = {Bs}: [{bs[0]}, {bs[1]}] (printed rules), [{bsd[0]}, {bsd[1]}] (derived)")
check(b[0]/bs[0] == 1201, f"printed a ln a coefficient / step value = {b[0]/bs[0]} (new errors of Tables VIII-X, T31-2..6)")
rows.append(('CORRECTED inputs (Tables I\'-III\', any representation; T31, G10, G12b)', +1, (0, 0)))
print("\n    variant                                                              s    b1 (a ln a)          b2 (a)")
for lab, s_, (x1, x2) in [('C (56) = Erratum (6) as printed', -1, (PRINTED['C56']['b1'], PRINTED['C56']['b2']))] + rows:
    print(f"    {lab:68s} {s_:+d}   {str(x1):18s} {str(x2):18s}   ({float(s_*x1):+.5f}, {float(s_*x2):+.5f})")

# ------------------------------------------------------------------------------------------------------- D3
print("\nD3. C (58) = Erratum (7) from (56)/a and (44)/a, kappa^2 = 16 pi G")
G = sp.Symbol('G', positive=True)
H = sp.Symbol('H', positive=True)
k2 = 16*pi*G
# nonlocal: (1/a){1 + s (kappa^2H^2/pi^2)[b1 a La + b2 a]} -> GH^2 [16 s b1/pi La + 16 s b2/pi]
s56 = PRINTED['C56']['outer']
coef_ln = sp.simplify(k2/pi**2*s56*PRINTED['C56']['b1']/G)
coef_c = sp.simplify(k2/pi**2*s56*PRINTED['C56']['b2']/G)
check(sp.simplify(coef_ln - PRINTED['C58']['c1']/pi) == 0 and sp.simplify(coef_c + PRINTED['C58']['c2']/pi) == 0,
      f"(58) nonlocal terms = (56)/a: GH^2[({coef_ln}) ln a + ({coef_c})]  (transcription correct)")
loc = sp.simplify(k2/(16*pi**2)/G)
check(loc == 1/pi, f"(44)/a gives -(GH^2/pi)(Dc4 - 3/4) ln(a)/a: the printed local term of (58) lacks 1/pi (T32-2)")

# ------------------------------------------------------------------------------------------------------- D4
print("\nD4. C (44) from its own inputs: the local terms of the printed C (43) (units kappa^2 H^2/(4pi)^2 for u~1)")
Dc1, Dc2, Dc3, Dc4 = sp.symbols('Dc1 Dc2 Dc3 Dc4')
fp2 = 16*pi**2
pieces = {'Dc1 (S1 + 4 S5)': (Dc1*fp2, [(1, '1', 1), (5, '1', 4)]), 'Dc2 S2 (printed)': (Dc2*fp2, [(2, '1', 1)]),
          'Dc3 S3': (Dc3*fp2, [(3, '1', 1)]), 'Dc4 S4': (Dc4*fp2, [(4, '1', 1)]),
          '(11/4) ln(aa\') S2': (R(11, 4), [(2, 'ln', 1)]), '(9/40) S6': (R(9, 40), [(6, '1', 1)]),
          '(11/2) ln(aa\') S6': (R(11, 2), [(6, 'ln', 1)]), '2 S3 (4-point)': (2, [(3, '1', 1)]),
          '-6 ln(aa\') S3': (-6, [(3, 'ln', 1)]), '-(3/2) ln(aa\') S4': (R(-3, 2), [(4, 'ln', 1)])}
src_tot = 0
for lab, (cf, terms) in pieces.items():
    nf = sp.expand(cf*sum(m*L.nonfalling(L.rhs(j, w)) for j, w, m in terms))
    src_tot += nf
    print(f"    {lab:22s} non-falling source {nf}")
u_d = sp.expand(L.late_solution(src_tot, 1))
u_p = sp.expand(L.late_solution(src_tot, 3))
print(f"    derived operator:  u~1_local = {u_d}")
print(f"    printed operator:  u~1_local = {u_p}")
check(sp.simplify(u_d - ((fp2*Dc3 + R(45, 4))*La - 6*La**2)) == 0,
      "derived operator, all printed local terms: (16pi^2 Dc3 + 45/4) ln a - 6 ln^2 a")
u_noL = sp.expand(L.late_solution(src_tot + 12*La, 1))
check(sp.simplify(u_noL - (fp2*Dc3 - R(3, 4))*La) == 0,
      "without the -6 ln(aa')H^4 term (which C drops): (16pi^2 Dc3 - 3/4) ln a  (G11 (c7))")
printed44 = -(Dc4 - R(3, 4))*La
check(sp.simplify(printed44 + u_noL.subs(Dc3, Dc4/fp2)) == 0,
      "C (44) = -1 x [(16pi^2 Dc3 - 3/4) ln a] with Dc4 for 16pi^2 Dc3: reversed sign, wrong counterterm, dropped ln(aa')H^4 (T29-3, G11)")

# ------------------------------------------------------------------------------------------------------- D5
print("\nD5. Corrected late-time result (ledger; check_G12a A5, check_G12b B5, check_G12c)")
c3 = sp.Symbol('c3')
S_tot = fp2*c3 + R(2, 3)
nonloc_T28 = R(161, 60) + R(-265, 6) + 0      # A V5 hidden/table constant + kinetic rep R + cross canonical
loc_T28 = fp2*Dc3 + 2
check(sp.simplify(nonloc_T28 + loc_T28 - (fp2*Dc3 - R(2369, 60))) == 0,
      f"T28 booking: local (16pi^2 Dc3 + 2) ln a + nonlocal ({nonloc_T28}) ln a = (16pi^2 Dc3 - 2369/60) ln a = (16pi^2 c3 + 2/3) ln a")
print("    (C.44'')+(C.56''):  u~ -> (1/sqrt(2k)) {1 + (kappa^2 H^2/(2^4 pi^2)) (16 pi^2 c3 + 2/3) ln a + O(kappa^2H^2)} + falling")
print("    (C.58''):          u_CC -> (1/sqrt(2k)) {1/a + (G H^2/pi)(16 pi^2 c3 + 2/3) ln(a)/a + O(G H^2/a)}")
print("    nonlocal a ln a and a coefficients: 0 in every representation, within (54) and at every k")
print("\n    comparison                       printed C v3 = Erratum            from its own inputs           corrected")
cmp_rows = [
    ("u~1: coefficient of a ln a", f"{float(s56*PRINTED['C56']['b1']):+.5f} k^2H^2/pi^2", f"{float(b[0]):+.5f} k^2H^2/pi^2", "0"),
    ("u~1: coefficient of a", f"{float(s56*PRINTED['C56']['b2']):+.5f} k^2H^2/pi^2", f"{float(b[1]):+.5f} k^2H^2/pi^2", "0"),
    ("u~1: coefficient of ln a", "-(Dc4 - 3/4) k^2H^2/16pi^2", "(16pi^2Dc3+45/4) k^2H^2/16pi^2", "(16pi^2c3+2/3) k^2H^2/16pi^2"),
    ("u~1: coefficient of ln^2 a", "0", "-6 k^2H^2/16pi^2", "0"),
    ("u_CC late-time leading term", "+2.3893 GH^2 ln a (grows)", "-2.3893 GH^2 ln a", "(GH^2/pi)(16pi^2c3+2/3) ln a/a"),
]
for r_ in cmp_rows:
    print(f"    {r_[0]:30s} {r_[1]:33s} {r_[2]:30s} {r_[3]}")

# ------------------------------------------------------------------------------------------------------- D6
print("\nD6. Late-time claims")
mp.mp.dps = 20
c1n = mp.mpf(3603)/(2**5*15*mp.pi)
c2n = mp.mpf(50033)/(2**6*15*mp.pi)
print(f"    printed (58): one-loop/tree = GH^2 a (c1 ln a - c2), c1 = {mp.nstr(c1n, 6)}, c2 = {mp.nstr(c2n, 6)}")
for gh2, ref in ((mp.mpf('1e-10'), 19.6), (mp.mpf('1e-12'), 23.9)):
    Nst = mp.findroot(lambda N: mp.log(gh2) + N + mp.log(c1n*N - c2n), (12, 40), solver='bisect')
    print(f"      GH^2 = {mp.nstr(gh2, 2)}: printed breakdown at N* = {mp.nstr(Nst, 4)} e-folds (not N ~ 1/(GH^2))")
    check(abs(Nst - ref) < 0.1, f"  T32-5 value {ref} reproduced")
rel = 2/(3*mp.pi)
print(f"    corrected, c3 = 0: one-loop/tree = (2/(3pi)) GH^2 ln a = {mp.nstr(rel, 5)} GH^2 N; resums to a^(nu - 1/2)")
print("    'nonlocal a ln a dominates, arbitrariness of the local counterterm negligible' (C p. 8): reversed after")
print("    correction -- the only late-time term is the counterterm-dependent ln a.")

# ------------------------------------------------------------------------------------------------------- D7
print("\nD7. Erratum items")
Dd = sp.Symbol('D')
d = sp.symbols('d1:6')
cc = {1: -d[0] + Dc1, 2: -d[1] + (Dd - 2)*d[0] + Dc2, 3: -d[2] + Dc3, 4: -d[3] + Dc4}
# C (34) structures d1..d5 (no d6); vertices: V[P1] = S1 + (D-2) S2 + 2(D-2) S5 (B (132)); printed V[P2] = S2; V[P3]; V[P4]
tot = {1: d[0] + cc[1], 2: d[1] + cc[2] + (Dd - 2)*cc[1], 3: d[2] + cc[3], 4: d[3] + cc[4],
       5: d[4] + 2*(Dd - 2)*cc[1]}
tot = {j: sp.expand(v.subs(d[4], 2*(Dd - 2)*d[0])) for j, v in tot.items()}     # C (42) d5 = 2(D-2) d1
check(all(not v.has(*d) for v in tot.values()),
      "item 1/2: with C (40)-(42) the renormalized (43) contains only Dc_i -- no d_i -- so (44), (56), (58) cannot "
      "depend on the d_i (T32-3)")
print("    renormalized coefficients: " + ", ".join(f"S{j}: {v}" for j, v in tot.items()))
check(R(1, 12) / R(1, 144) == 12, "item 3: Table III weight kappa kappa~/kappa^2 = 1/12 (G11) versus the 2017 kappa~^2 = 1/144")
ERRATUM = [
    ("1", "d1..d5, (E1)-(E5) = v3 (35)-(39)",
     "d1, d5: fixed-by-erratum (T28-1); d2, d3, d4: erratum-wrong (T28-2..4); no downstream effect"),
    ("2", "(56), (58) -> (E6), (E7) = v3",
     "erratum-wrong: reason misattributed (T32-3); outer sign opposite to own inputs (T32-1, G11); coefficients carry "
     "T29-1, T29-2, T31-2..6 and the inherited input errors; corrected bracket 0; (E7) local term: Dc4 for c3, -3/4, "
     "no 1/pi (T29-3, T32-2)"),
    ("3", "App. A sentence, Table III header (kappa kappa~), Table III row 1 = 0",
     "fixed-by-erratum (T28-5; row 1: T26-3/T31-7); Table III keeps inherited T26-1/T26-2 content errors; "
     "the Table I half keeps +kappa~^2 (correct -4 kappa~^2; moot, Table I' = 0)"),
    ("4", "captions of VIII, X: (4pi)^4", "fixed-by-erratum (T31-11)"),
    ("5", "acknowledgment (ITU-BAP 39955)", "fixed-by-erratum, non-technical; present in v3 (render p. 8)"),
    ("pre", "opening statement: corrections leave the conclusion unaffected",
     "true for the Erratum's own changes; false for the complete correction: the a ln a growth does not survive"),
]
for it, what, cls in ERRATUM:
    print(f"    item {it:4s} {what:62s} -> {cls}")

print("\nG12d: ALL CHECKS PASSED" if ok else "\nG12d: SOME CHECKS FAILED")
