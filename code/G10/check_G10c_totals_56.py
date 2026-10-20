"""check_G10c_totals_56.py -- G10 part (c): the Totals and C (56) from exact particular solutions.

Purpose / equations checked
    C (27)-(33), (56), Erratum (6) (and item 2), with the source built from the Totals of Tables VIII-X.
    Both operators:  printed  [d_t^2 + 3H d_t]  (C (27))   and   derived  [d_t^2 + H d_t]  (ledger T29-1).
    With theta = a d/da (d_t = H theta) and H = 1:  (theta^2 + c theta) P = src,  c = 3 (printed), 1 (derived);
    u~ = u~0 {1 + (kappa^2 H^2/(4pi)^2) P}  for a source  RHS(27) = u~0 H^4/(4pi)^2 * src  (per kappa^2).

Method
    (c1) exact particular solutions for every source a^n ln^m a (n = 1, 0, -1, -2; m = 0, 1, 2) by a
         polynomial-in-ln a ansatz (extra power of ln a for resonant n = 0, -c), residual checked = 0;
         compared with the printed rules (28)-(33).
    (c2) (56): sources from (i) the printed Totals, (ii) G10's derived Totals from the printed inputs
         (check_G10b), weights (1, 1, 1/12) explicit and, for Erratum item 2, the pre-Erratum 1/144;
         solved with: printed rules (28)+(31); exact solutions of the printed operator; exact solutions
         of the derived operator.  Compared with (56) = Erratum (6), coefficient and sign.
    (c3) OUR corrected inputs: complete source through O(a^-2) (nonlocal constants of check_G10b plus the
         ledger's local pairing) -> exact particular solutions with both operators.
    (c4) numerical test of (c1)-(c3): the ODE is solved by Green's-function quadrature from a = 1 with zero
         initial data, using the EXACT closed-form sources (all orders in 1/a, from g10_tables.table_exact),
         and compared at a = 10^2..10^4 with the exact particular solution plus fitted homogeneous terms.

Expected result
    printed rules (28)-(30), (32), (33) solve the printed operator; (31) does not (residual a/4).
    Printed Totals + (28)+(31) reproduce |(56)| exactly but with the opposite outer sign (ledger T32-1);
    the 1/144 weight gives other numbers (T32-3); derived Totals give [-1/2560, 1731/5120] (printed rules),
    [-1/1280, 433/640] (derived operator).  Corrected: no a ln a or a in u~1; u~1 = S ln a (derived) or
    (S/3) ln a (printed operator), S = (4pi)^2 c3 + 2/3.  Numerical residuals small.
    Final line 'G10c: ALL CHECKS PASSED'.
Runtime ~ 2-3 min (exact-source quadrature).
"""
import sympy as sp
import mpmath as mp
import g10_engine as G
import g10_tables as T
import printed_G10 as P
import corrected_G10 as CI

a, La = G.a, G.La
R = sp.Rational
ok = True


def theta(f):
    return sp.expand(a*G.d_a_series(f))


def Lop(f, c):
    return sp.expand(theta(theta(f)) + c*theta(f))


def particular(n, m, c):
    """exact particular solution of (theta^2 + c theta) P = a^n La^m"""
    res = (n == 0) or (n == -c)
    deg = m + (1 if res else 0)
    qs = sp.symbols('q0:%d' % (deg + 1))
    ans = a**n*sum(q*La**j for j, q in enumerate(qs) if not (res and j == 0))
    eq = sp.expand(Lop(ans, c) - a**n*La**m)
    sol = sp.solve(sp.Poly(sp.expand(eq/a**n), La).coeffs(), qs, dict=True)[0]
    Pp = sp.expand(ans.subs(sol).subs({q: 0 for q in qs}))
    assert sp.expand(Lop(Pp, c) - a**n*La**m) == 0
    return Pp


def solve_source(src, c):
    out = 0
    for t in sp.Add.make_args(sp.expand(src)):
        if t == 0:
            continue
        n = G.apower(t)
        m = sp.degree(t, La) if t.has(La) else 0
        coeff = sp.expand(t/(a**n*La**m))
        out += coeff*particular(int(n), int(m), c)
    return sp.expand(out)


print('== (c1) exact particular solutions (theta^2 + c theta)P = src;  Constant / homogeneous parts dropped ==')
srcs = {'a': a, '1': sp.Integer(1), '1/a': 1/a, 'a ln a': a*La, 'ln a': La, 'ln a/a': La/a}
for name, sv in srcs.items():
    p3 = solve_source(sv, 3)
    p1 = solve_source(sv, 1)
    pr = P.RULES[name]
    r_pr = sp.expand(Lop(pr, 3) - sv)
    # the printed rule is acceptable if it differs from the exact one only by homogeneous terms (const, a^-3)
    hom_ok = all(G.apower(t) in (0, -3) and not t.has(La) for t in sp.Add.make_args(sp.expand(pr - p3)) if t != 0)
    print('  src %-7s printed op: %-28s derived op: %-30s printed rule %-22s residual on printed op: %s'
          % (name, p3, p1, pr, r_pr))
    if name == 'a ln a':
        ok &= (r_pr == a/4)
    else:
        ok &= (r_pr == 0)

print('\n== (c2) (56) / Erratum (6) ==')
A_pr = P.TOTAL_VIII[0] + P.TOTAL_IX[0] + R(1, 12)*P.TOTAL_X[0]
B_pr = P.TOTAL_VIII[1] + P.TOTAL_IX[1] + R(1, 12)*P.TOTAL_X[1]
print('  printed Totals, weights (VIII, IX, X) = (as printed, as printed, 1/12):  A = %s, B = %s' % (A_pr, B_pr))
# derived Totals (check_G10b, from the printed inputs): VIII x1/144, IX raw, X raw x 1/12
derived = {}
for tname, tab, w in (('VIII', P.TABLE_I, R(1, 144)), ('IX', P.TABLE_II, 1), ('X', P.TABLE_III, R(1, 12))):
    s_ = T.table_series(T.printed_rows(tab), w)
    A_, B_, rest = T.paper_format(s_)
    derived[tname] = (A_, B_, rest)
A_dv = sum(v[0] for v in derived.values())
B_dv = sum(v[1] for v in derived.values())
print('  G10 derived Totals from the printed inputs: VIII %s, IX %s, X(x1/12) %s -> A = %s, B = %s'
      % tuple([derived[k][:2] for k in ('VIII', 'IX', 'X')] + [A_dv, B_dv]))
A_144 = P.TOTAL_VIII[0] + P.TOTAL_IX[0] + R(1, 144)*P.TOTAL_X[0]
B_144 = P.TOTAL_VIII[1] + P.TOTAL_IX[1] + R(1, 144)*P.TOTAL_X[1]


def coeffs56(A, B, how):
    """u~/u~0 - 1 = (kappa^2 H^2/pi^2) [cL a ln a + ca a] + ...;  P/(16) since kappa^2 H^2/(4pi)^2 = (kappa^2H^2/pi^2)/16"""
    src = A*a*La + B*a
    if how == 'printed rules':
        Pp = A*P.RULES['a ln a'] + B*P.RULES['a']
    elif how == 'printed operator (exact)':
        Pp = solve_source(src, 3)
    else:
        Pp = solve_source(src, 1)
    Pp = sp.expand(Pp/16)
    return Pp.coeff(a, 1).coeff(La, 1), Pp.coeff(a, 1).subs(La, 0)


pc = (P.EQ56['outer_sign']*P.EQ56['c_L'], P.EQ56['outer_sign']*P.EQ56['c_a'])
print('  printed (56) = Erratum (6): u~/u~0 - 1 = (kappa^2H^2/pi^2)[%s a ln a + %s a]  (outer sign included)' % pc)
print('  Erratum (6) identical to v3 (56):', P.ERRATUM6 == P.EQ56)
table = []
for lab, (A, B) in (('printed Totals, w_X = 1/12', (A_pr, B_pr)), ('printed Totals, w_X = 1/144', (A_144, B_144)),
                    ('G10 derived Totals (printed inputs)', (A_dv, B_dv))):
    for how in ('printed rules', 'printed operator (exact)', 'derived operator (exact)'):
        cL, ca = coeffs56(A, B, how)
        tag = ''
        if (cL, ca) == pc:
            tag = '= (56)'
        elif (-cL, -ca) == pc:
            tag = '= (56) with the outer sign reversed'
        table.append((lab, how, cL, ca, tag))
        print('    %-36s %-26s [%s a ln a + %s a]  %s' % (lab, how, cL, ca, tag))
ok &= table[0][4] == '= (56) with the outer sign reversed'
ok &= not any(t[4] == '= (56)' for t in table)
ok &= (table[6][2], table[6][3]) == (R(-1, 2560), R(1731, 5120))
ok &= (table[8][2], table[8][3]) == (R(-1, 1280), R(433, 640))
ok &= (table[3][2], table[3][3]) == (R(-1129, 23040), R(29869, 46080))

print('\n== (c3) OUR corrected inputs: complete late-time source and u~1 (both operators) ==')
reps = {'II': 'R', 'III': 'canonical', 'I': 'V5'}
src_nl = 0
for src_, rep in reps.items():
    src_nl += T.table_series(getattr(CI, 'TABLE_' + src_)[rep], CI.NU[src_])
src_nl = sp.expand(src_nl)
local = sum(CI.LOCAL_D3[(k, v)] for k, v in reps.items()) + CI.FOURPOINT
c3 = sp.Symbol('c3hat')        # (4 pi)^2 c3: finite counterterm coefficient (T32 (5))
src_tot = sp.expand(src_nl + local + c3)
print('  nonlocal source (II\' R + III\' canonical + I\' V5, nu incl.), through O(a^-2):', src_nl)
print('  + local H^4 a^2 delta^4 terms (ledger pairing) %s + (4pi)^2 c3:  S_tot = %s + O(a^-2)'
      % (local, sp.expand(src_tot).subs(a, sp.oo) if False else sp.nsimplify(src_tot.coeff(a, 0))))
ok &= sp.expand(src_tot.coeff(a, 0) - (R(2, 3) + c3)) == 0
for c, name in ((1, 'derived'), (3, 'printed')):
    u1 = solve_source(src_tot, c)
    nf = sp.collect(sum(t for t in sp.Add.make_args(u1) if G.apower(t) >= 0), La)
    print('  %s operator: P = %s' % (name, sp.collect(u1, [La, a])))
    print('     non-falling part: %s' % nf)
    ok &= not any(G.apower(t) > 0 for t in sp.Add.make_args(u1))
# representation independence of S_tot
alt = 0
for src_, rep in {'II': 'canonical', 'III': 'R2', 'I': 'V5b'}.items():
    alt += T.table_series(getattr(CI, 'TABLE_' + src_)[rep], CI.NU[src_]) + CI.LOCAL_D3[(src_, rep)]
alt = sp.expand(alt + CI.FOURPOINT)
print('  other bookings (II\' canonical, III\' R2, I\' V5b): constant %s, falling %s'
      % (alt.coeff(a, 0), sp.expand(alt - alt.coeff(a, 0))))
ok &= alt.coeff(a, 0) == R(2, 3)

print('\n== (c4) numerical check: Green\'s-function quadrature with the EXACT closed-form sources ==')
mp.mp.dps = 30


A0 = 2      # start of the integration: Dop^N of the exact S_K is singular like (a-1)^-k at the initial
            # time a = 1 (sharp initial surface); starting at a0 = 2 changes P only by homogeneous terms.


def green_solve(fsrc, c, aval):
    """P(a) for (theta^2 + c theta)P = src, P(a0) = P'(a0) = 0:
       P(tau) = int_tau0^tau (1 - e^{-c(tau-s)})/c src(e^s) ds"""
    tau = mp.log(aval)
    g = lambda s_: (1 - mp.exp(-c*(tau - s_)))/c*fsrc(mp.exp(s_))
    pts = [mp.log(A0)] + [mp.log(x) for x in (5, 20, 100, 1000) if mp.log(x) < tau] + [tau]
    return mp.quad(g, pts)


cases = []
# (i) printed inputs: complete exact source of VIII (x1/144) + IX + X (x1/12)
ex_pr = sum(T.table_exact(T.printed_rows(tab), w) for tab, w in
            ((P.TABLE_I, R(1, 144)), (P.TABLE_II, 1), (P.TABLE_III, R(1, 12))))
ser_pr = sum(derived[k][0]*a*La + derived[k][1]*a + derived[k][2] for k in derived)
cases.append(('printed inputs (VIII/144 + IX + X/12)', ex_pr, sp.expand(ser_pr)))
# (ii) corrected nonlocal source II' R + III' canonical/12 (+ I' V5 with -1/36)
ex_co = sum(T.table_exact(getattr(CI, 'TABLE_' + s_)[r], CI.NU[s_]) for s_, r in reps.items())
cases.append(('corrected nonlocal (II\' R + III\' can./12 + I\' V5/(-36))', ex_co, src_nl))
worst = 0
for lab, exs, ser in cases:
    fsrc = sp.lambdify(a, exs, modules='mpmath')
    # exact source vs its series through a^-2 at a = 1e3
    d = complex(fsrc(mp.mpf(1000))) - complex(sp.N(ser.subs({La: sp.log(1000), a: 1000}), 30))
    print('  %s: |exact - series| at a = 1e3: %.2e   (Im exact source %.1e)' % (lab, abs(d), abs(complex(fsrc(mp.mpf(1000))).imag)))
    fre = lambda x, f=fsrc: mp.re(f(x))
    for c in (1, 3):
        Ppart = solve_source(ser, c)
        hom = [sp.Integer(1), a**(-c)]
        avals = [100, 1000, 10000]
        diffs = []
        for av in avals:
            num = green_solve(fre, c, av)
            pv = sp.N(Ppart.subs({La: sp.log(av), a: av}), 30)
            diffs.append(complex(num - mp.mpf(sp.re(pv))))
        # fit C0 + C1 a^-c on the last two points, predict the first
        x1, x2 = 1.0/1000**c, 1.0/10000**c
        C1 = (diffs[1] - diffs[2])/(x1 - x2)
        C0 = diffs[2] - C1*x2
        pred = C0 + C1/100**c
        rel = abs(diffs[0] - pred)/max(1.0, abs(complex(sp.N(Ppart.subs({La: sp.log(100), a: 100})))))
        worst = max(worst, rel)
        print('     c=%d: P_num - P_part at a=1e2,1e3,1e4: %s ; homogeneous fit C0=%.6g, C1=%.4g;'
              ' residual of fit at 1e2 (rel. to |P|): %.1e'
              % (c, ', '.join('%.8g' % x.real for x in diffs), C0.real, C1.real, rel))
print('  (residuals are O(a^-3 ln^k a) remainders of the source series, small vs |P| ~ a ln a or ln a)')
print('  near the initial time the exact source behaves like (a-1)^-k (sharp initial surface): e.g. src(1.001) =',
      ['%.3e' % float(mp.re(sp.lambdify(a, ex_, modules='mpmath')(mp.mpf('1.001')))) for _, ex_, _s in cases])
ok &= worst < 1e-3

print('\nG10c: ALL CHECKS PASSED' if ok else '\nG10c: FAILURES')
