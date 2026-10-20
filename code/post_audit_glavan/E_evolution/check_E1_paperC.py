"""check_E1_paperC.py -- task E, input (1): Paper C as printed, and what its printed tables give with the corrected
operator.

Purpose
    Late-time one-loop correction to the conformally coupled mode function for the inputs of Paper C
    (Boran, Kahya, Park, arXiv:1708.01831v3 = Phys. Rev. D 96, 105003 with the Erratum PRD 98, 029903(E)):
      (1a) C's own result: (56) = Erratum (6), (58) = Erratum (7), with the local part (44);
      (1b) C's printed result Tables VIII-X (Totals as printed), but with the definition-sign chain and the corrected
           operator d_t^2 + H d_t (audit S39 = T29-1), plus the printed local line of C (43);
      (1c) C's printed input Tables I-III with every later step done correctly (exact late-time engine of the audit's
           G10, copied unchanged) and the corrected operator; the k dependence from the audit's T33 closed forms.
    Rescaled and physical frames; whether any finite counterterm removes the secular growth.

Equations
    C (27), (28)-(33), (43), (44), (54), (55), (56), (58); Erratum (6), (7); audit T29 (operator and rules), T31/G10
    (rows from Tables I-III), T32 (sign chain, assembly), T33 (exact-in-k leading coefficients for printed inputs).

Method
    Exact rational arithmetic (sympy).  Physical-time equation (theta^2 + c theta + k^2/a^2) u~1 = R, theta = a d/da,
    H = 1, c = 1 (corrected) or 3 (printed); exact particular solutions for the sources a ln a, a and polynomials in
    ln a (g12_local.late_solution, unchanged copy of code/G12).  Units: R in kappa^2 u~0(0,k) H^4/(4pi)^2,
    u~1/u~0 in kappa^2 H^2/(4pi)^2 = G H^2/pi.

Expected result
    (1a) u~1/u~0 = (1201/160) a ln a - (50033/960) a - (Dc4 - 3/4) ln a  [= C (56) + (44)];
         u_CC sqrt(2k) -> 1/a + (G H^2/pi)[(1201/160) ln a - 50033/960] + ...  (non-redshifting; 19.6 e-folds to
         |kappa^2 u~1/u~0| = 1 at G H^2 = 1e-10).
    (1b) RHS = a[-(1201/40) ln a + 42827/240]; corrected operator: u~1/u~0 = -(1201/80) a ln a + (13409/120) a
         + (16 pi^2 Dc3 + 45/4) ln a - 6 ln^2 a.
    (1c) RHS = a[-(1/40) ln a + 1729/80] + (4349/80) ln^2 a - (2029/48) ln a + const; corrected operator:
         u~1/u~0 = -(1/80) a ln a + (433/40) a + (4349/240) ln^3 a + ...; at finite k the a ln a, a coefficients
         become -F(k)/80 and (1723 F + 2 h)/160 + 3F/160 (T33), so (54) is only the k|eta_i| -> 0 limit here.
    No choice of Dc1..Dc4 removes the growth in (1a)-(1c).  Ends with 'E1: ALL CHECKS PASSED'.
Runtime: about 2 s.
"""
import sys
import time
import sympy as sp
import mpmath as mp
import e_inputs as EI
import printed_G10 as PG
import g10_tables as GT
import g10_engine as GE
import g12_local as GL

t_start = time.time()
R = sp.Rational
pi = sp.pi
ok = True


def check(cond, msg):
    global ok
    print(('  [ok]   ' if cond else '  [FAIL] ') + msg)
    ok = ok and bool(cond)


a = sp.Symbol('a', positive=True)
La = GL.La
G_ = sp.Symbol('G', positive=True)
dc1, dc2, dc3, dc4 = EI.dc1, EI.dc2, EI.dc3, EI.dc4


def particular_aLa(A, B, c):
    """(theta^2 + c theta) u = a (A ln a + B)  ->  u = a (q1 ln a + q0), exact"""
    q1 = sp.nsimplify(A)/(1 + c)
    q0 = (sp.nsimplify(B) - q1*(2 + c))/(1 + c)
    return sp.simplify(q1), sp.simplify(q0)


def breakdown_efolds(f, GH2=mp.mpf('1e-10')):
    """first N with |G H^2/pi * f(N)| = 1 (f = u~1/u~0 in units G H^2/pi as a function of N = ln a)"""
    g = lambda N: abs(GH2/mp.pi*f(N)) - 1
    Ns = [mp.mpf(j)/4 for j in range(8, 400)]
    for N0, N1 in zip(Ns[:-1], Ns[1:]):
        if g(N0) < 0 <= g(N1):
            return mp.findroot(g, (N0, N1), solver='bisect')
    return None


print('E1. Paper C (arXiv:1708.01831v3 = PRD 96, 105003 + Erratum) as printed; units G H^2/pi = kappa^2 H^2/(4pi)^2')

# ------------------------------------------------------------------------------------------------------- (1a)
print('\n(1a) C (56) = Erratum (6), C (58) = Erratum (7), C (44), as printed')
c56 = EI.PAPER_C['C56']
u1a_nl = sp.expand(16*c56['outer_sign']*(c56['X1']*a*La + c56['X2']*a))
u1a_loc = EI.PAPER_C['C44']['lna_coef_in_kappa2H2_over_16pi2']*La
print('   C (56): u~ ~ (1/sqrt(2k)){1 - (kappa^2 H^2/pi^2)[-(3603/(2^9 15)) a ln a + (50033/(2^10 15)) a]}')
print('   => u~1/u~0 (nonlocal) =', u1a_nl, ';   C (44): u~1/u~0 (local) =', u1a_loc)
check(u1a_nl == R(1201, 160)*a*La - R(50033, 960)*a, 'C (56): u~1/u~0 = (1201/160) a ln a - (50033/960) a')
c58 = EI.PAPER_C['C58']
check(sp.simplify(c58['c1'] - u1a_nl.coeff(a).coeff(La)/pi) == 0 and
      sp.simplify(c58['c2'] + u1a_nl.coeff(a).subs(La, 0)/pi) == 0,
      'C (58) nonlocal terms = (56)/a with kappa^2 = 16 pi G (G H^2 [(3603/(2^5 15 pi)) ln a - 50033/(2^6 15 pi)])')
print('   C (58) local term -G H^2 (Dc4 - 3/4) ln(a)/a = (44)/a without the factor 1/pi (audit typo C71)')
print('   physical frame (C (58)): u_CC sqrt(2k) -> 1/a + G H^2 [2.38931 ln a - 16.5896] + ...: a non-redshifting term;')
print('   relative to the tree mode 1/a it grows like a ln a (the claimed secular growth).')
f1a = lambda N: R(1201, 160)*mp.exp(N)*N - R(50033, 960)*mp.exp(N) + R(3, 4)*N
Nb = breakdown_efolds(f1a)
print(f'   |kappa^2 u~1/u~0| = 1 at G H^2 = 1e-10 after N* = {mp.nstr(Nb, 4)} e-folds (Dc4 = 0)')
check(abs(Nb - mp.mpf('19.62')) < 0.01, 'printed breakdown after 19.6 e-folds (audit T32-5, G12d D6)')

# ------------------------------------------------------------------------------------------------------- (1b)
print('\n(1b) C\'s printed result Tables VIII-X (Totals as printed), definition-sign chain, corrected operator')
w = {'VIII': 1, 'IX': 1, 'X': R(1, 12)}      # VIII already contains 1/144, X is raw (audit K13)
tot = {'VIII': PG.TOTAL_VIII, 'IX': PG.TOTAL_IX, 'X': PG.TOTAL_X}
A_p = sum(w[t]*tot[t][0] for t in tot)
B_p = sum(w[t]*tot[t][1] for t in tot)
print(f'   RHS of (27) = a[({A_p}) ln a + ({B_p})]  (printed Totals with weights 1, 1, 1/12)')
check(A_p == -R(1201, 40) and B_p == R(42827, 240), 'A = -1201/40, B = 42827/240 (audit T32, G12d)')
q1_r, q0_r = A_p/4, (B_p - A_p)/4                                     # printed rules (28) + (31), c = 3
check(q1_r/16 == c56['X1'] and q0_r/16 == c56['X2'],
      "paper's own step ((28)+(31)) reproduces the bracket of (56) with outer sign +1 (printed -1: audit T32-1)")
q1, q0 = particular_aLa(A_p, B_p, 1)
print(f'   corrected operator (c = 1), exact particular solution: u~1/u~0 (nonlocal) = ({q1}) a ln a + ({q0}) a')
check(q1 == -R(1201, 80) and q0 == R(13409, 120), 'u~1/u~0 = -(1201/80) a ln a + (13409/120) a '
      '[= kappa^2H^2/pi^2 x (-1201/1280, 13409/1920), audit G12d]')
# local line of C (43) with the corrected operator
nf_loc = 0
print('   local part: the printed local line of C (43) (Delta c family, 4-point 2, 9/40, ln(aa\') terms) on the tree mode:')
for (j, wt, coef) in EI.PAPER_C['C43_local']['terms']:
    nf = GL.nonfalling(GL.rhs(j, 'ln' if wt == 'ln' else '1'))
    nf_loc += sp.expand(coef*nf)
    wlab = "ln(aa') " if wt == 'ln' else ''
    print(f'     {coef!s:>16} x ({wlab}S{j}): non-falling source {sp.expand(coef*nf)}')
nf_loc = sp.expand(nf_loc)
u1_loc_b = sp.expand(GL.late_solution(nf_loc, 1))
print(f'   total non-falling local source {nf_loc};  corrected operator: u~1/u~0 (local) = {u1_loc_b}')
check(sp.simplify(u1_loc_b - ((16*pi**2*dc3 + R(45, 4))*La - 6*La**2)) == 0,
      'local: (16 pi^2 Dc3 + 45/4) ln a - 6 ln^2 a; Dc1, Dc2, Dc4 give no non-falling source (audit G12d D4)')
without = sp.expand(GL.late_solution(sp.expand(nf_loc - (-6)*GL.nonfalling(GL.rhs(3, 'ln'))), 1))
check(sp.simplify(without - (16*pi**2*dc3 - R(3, 4))*La) == 0,
      'without the -6 ln(aa\')H^4 term (dropped by C): (16 pi^2 Dc3 - 3/4) ln a; C (44) prints -(Dc4 - 3/4) ln a '
      '(sign reversed, Dc4 for 16 pi^2 Dc3: audit B19)')
print('   physical frame: u_CC sqrt(2k) -> 1/a + (G H^2/pi)[-(1201/80) ln a + 13409/120] + (local) ln(a)/a ...: '
      'still non-redshifting')
f1b = lambda N: -R(1201, 80)*mp.exp(N)*N + R(13409, 120)*mp.exp(N) + R(45, 4)*N - 6*N**2
Nb_b = breakdown_efolds(f1b)
print(f'   |kappa^2 u~1/u~0| = 1 at G H^2 = 1e-10 after N* = {mp.nstr(Nb_b, 4)} e-folds (Dc3 = 0)')
check(Nb_b is not None and 15 < Nb_b < 25, 'secular growth with breakdown after about 20 e-folds remains')

# ------------------------------------------------------------------------------------------------------- (1c)
print('\n(1c) C\'s printed input Tables I-III (rows without nabla^2, G10 transcription), all later steps correct,')
print('     exact late-time engine (G10 route L, copied), k -> 0 (C (54)), weights as printed (1/144, 1, 1/12)')
nu = PG.W_PRINTED_READING
total = 0
for name, tab in (('I', PG.TABLE_I), ('II', PG.TABLE_II), ('III', PG.TABLE_III)):
    ser = GT.table_series(GT.printed_rows(tab), nu[name])
    A_, B_, rest = GT.paper_format(ser)
    print(f'   Table {name}: a[({A_}) ln a + ({B_})]; non-falling rest: {sp.expand(GT.nonfalling(rest))}')
    total += ser
A_c, B_c, rest_c = GT.paper_format(sp.expand(total))
nf_rest_g10 = sp.expand(GT.nonfalling(rest_c))
print(f'   total (G10 engine as in the audit): a[({A_c}) ln a + ({B_c})] + {nf_rest_g10}')
check(A_c == -R(1, 40) and B_c == R(1729, 80), 'A = -1/40, B = 1729/80 (audit T31 step Totals, G10b)')
# The printed Table II row 4 entry is gamma ln(aa')/x (gamma = -30).  G10's 'G' branch (g10_tables.row_value, g10_engine
# S_raw with lnaprime=True) applies the weight ln a' = ln a + ln s only; the ln a part,  gamma ln a * a^(3-2) S_3[1/x],
# is missing.  It does not touch the a ln a, a coefficients (paper format), only the non-falling rest.
gam4 = [row for row in PG.TABLE_II if row[1] == 3 and row[2] == 0][0][5]
missing = sp.expand(GT.nonfalling(sp.expand(nu['II']*gam4*GE.La*a*GT.S(3, 'W'))))
print(f'   missing in G10 (ln a part of the printed ln(aa\') entry of Table II row 4, gamma = {gam4}): {missing}')
check(sp.simplify(missing - (30*GE.La**2 - 30*GE.La)) == 0,
      'the missing ln a part is +30 ln^2 a - 30 ln a (an inconsistency of the audit\'s G10 code; no conclusion uses it)')
nf_rest = sp.expand(nf_rest_g10 + missing)
print(f'   total, complete: a[({A_c}) ln a + ({B_c})] + {nf_rest}')
s2, s1 = nf_rest.coeff(GE.La, 2), nf_rest.coeff(GE.La, 1)
s0 = sp.expand(nf_rest - s2*GE.La**2 - s1*GE.La)
check(s2 == R(4349, 80) and s1 == -R(2029, 48) and sp.simplify(s0 - (-749*pi**2/120 - R(769, 48))) == 0,
      'non-falling rest (4349/80) ln^2 a - (2029/48) ln a - 769/48 - 749 pi^2/120 (= T33 k^0, independent engine)')
q1c, q0c = particular_aLa(A_c, B_c, 1)
logpart = sp.expand(GL.late_solution(sp.expand((s2*GE.La**2 + s1*GE.La + s0).subs(GE.La, La)), 1))
print(f'   corrected operator: u~1/u~0 (nonlocal) = ({q1c}) a ln a + ({q0c}) a + {logpart}')
check(q1c == -R(1, 80) and q0c == R(433, 40), 'u~1/u~0 = -(1/80) a ln a + (433/40) a + ... (audit G12d, T33)')
check(logpart.coeff(La, 3) == R(4349, 240) and logpart.coeff(La, 2) == -R(36239, 480),
      'subleading: (4349/240) ln^3 a - (36239/480) ln^2 a (T33 derived operator, k^0)')
print('   plus the printed local line of C (43) as in (1b): (16 pi^2 Dc3 + 45/4) ln a - 6 ln^2 a')
f1c = lambda N: -R(1, 80)*mp.exp(N)*N + R(433, 40)*mp.exp(N)
Nb_c = breakdown_efolds(f1c)
print(f'   |kappa^2 u~1/u~0| = 1 at G H^2 = 1e-10 after N* = {mp.nstr(Nb_c, 4)} e-folds')
# finite k (T33 closed forms; printed inputs): A(k) = -F/40, B(k) = (1723/80)F + h/40
mp.mp.dps = 30


def Fk(kv):
    kv = mp.mpf(kv)
    return mp.si(2*kv)/(2*kv) + 1j*(mp.euler + mp.log(2*kv) - mp.ci(2*kv))/(2*kv)


def hk(kv, P=90):
    kv = mp.mpf(kv)
    s = mp.mpc(0)
    for p in range(P + 1):
        for m in range(p//2 + 1):
            n = p - 2*m
            Om = sum(mp.mpf(1)/(2*j + 1) for j in range(m + 1))
            s += (1j**n/mp.factorial(n))*((-1)**m/mp.factorial(2*m + 1))*kv**p*(1/mp.mpf(p + 1)**2 + 2*Om/(p + 1))
    return s


print('   finite k (T33 closed forms for the printed inputs; eta_i = -1/H, k in units of H a(eta_i)):')
print('     k     F(k)                 a ln a coef (A/2)          a coef (B/2 - 3A/4)        |A(k)/A(0)|')
t33f = {'0.3': (mp.mpc('-0.012253', '-0.001847'), mp.mpc('10.61095', '1.59866')),
        '1': (mp.mpc('-0.010034', '-0.005296'), mp.mpc('8.69058', '4.58374')),
        '3': (mp.mpc('-0.002968', '-0.005077'), mp.mpc('2.57641', '4.39491'))}
for kv in ('0.3', '1', '3'):
    Fv, hv = Fk(kv), hk(kv)
    Ak, Bk = -Fv/40, mp.mpf(1723)/80*Fv + hv/40
    u_aL, u_a = Ak/2, Bk/2 - 3*Ak/4
    print(f'     {kv:4s}  {mp.nstr(Fv, 8):22s} {mp.nstr(u_aL, 6):26s} {mp.nstr(u_a, 8):26s} {mp.nstr(abs(Fv), 4)}')
    ref = t33f[kv]
    check(abs(u_aL - ref[0]) < 1e-5 and abs(u_a - ref[1]) < 1e-4,
          f'k = {kv}: equal to the stored T33 values (part (f), derived operator)')
check(abs(hk('1e-8') - 3) < 1e-7 and abs(Fk('1e-8') - 1) < 1e-6, 'k -> 0: F -> 1, h -> 3, i.e. A -> -1/40, B -> 1729/80')
print('   => with the printed inputs the a ln a and a terms survive at finite k, with k-dependent complex coefficients')
print('      (|F| = 0.99, 0.91, 0.47 at k/H = 0.3, 1, 3): (54) is the k|eta_i| -> 0 limit, not exact, for these inputs.')

# ------------------------------------------------------------------------------------------------------- verdict
print('\nCounterterms and secular growth for input (1)')
for lab, (j, wt) in {'Dc1 (S1 + 4 S5)': (1, '1'), 'Dc2 S2': (2, '1'), 'Dc3 S3': (3, '1'), 'Dc4 S4': (4, '1')}.items():
    nf = GL.nonfalling(GL.rhs(j, wt)) + (4*GL.nonfalling(GL.rhs(5, '1')) if j == 1 else 0)
    print(f'   {lab:16s}: non-falling source per unit coefficient = {sp.simplify(nf)}')
check(all(GL.nonfalling(GL.rhs(j, '1')) == 0 for j in (1, 2, 4, 5)) and GL.nonfalling(GL.rhs(3, '1')) == 1,
      'a finite counterterm gives at most a constant source (-> c ln a); it cannot cancel a ln a, a or ln^2 a')
print('   (1a)-(1c): the a ln a and a terms come from the nonlocal tables (their large-|y| tails, audit T31/T33) and the')
print('   -6 ln^2 a from the printed local ln(aa\')H^4 term (fixed coefficient); no choice of Dc1..Dc4 removes the growth.')

print('\nE1: ALL CHECKS PASSED' if ok else '\nE1: SOME CHECKS FAILED')
sys.stdout.flush()
print(f'[runtime {time.time() - t_start:.0f} s]', file=sys.stderr)
