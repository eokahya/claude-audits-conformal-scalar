"""check_corrected_numeric.py -- T31 sequential pass: numerical test of the corrected late-time Totals.

Purpose
    check_corrected.py finds that every corrected Table (I' T12 V5/V5b, II' T24 R/canonical, III' T26
    canonical/R3/R2), fed through entry = nu c a^(p-2) Dop^N S_K[f], has a Total that is a pure constant
    through O(a^0).  Here the Totals are rebuilt from the EXACT closed forms of engine_T31.py (all orders
    in 1/a; ln(1-1/a) and Li_2(1/a) kept exactly; Dop applied exactly by the chain rule, a different code
    path from the truncated series of check_corrected.py), evaluated with mpmath (80 digits) at
    a = 1e2 ... 1e20, and compared with the constant.  The W2 pair is the exact -2 (ln a - 1 + 1/a).
Checks
    (i)  |Total(a) - constant| falls at least like ln^2(a)/a (no a ln a, a, ln^2 a or ln a term);
    (ii) for one representation (Table II' rep R) the individual row functions grow like a ln a, a and
         ln^2 a, so the cancellation in the Total is between rows (shown by printing one row);
    (iii) the differences between representations of the same kernel are constant for ALL a (tested at
         a = 2, 5, 1e2, 1e6 with 120-digit arithmetic, to 60 digits), as contact terms under (54) require.
Expected result: the scaled remainders |Total - c| a / ln^2 a stay bounded and small; 'OK'.
Runtime: about 50 s.
"""
import sympy as sp
import mpmath as mp
import engine_T31 as E
import corrected_inputs as CI

DPS = 80
mp.mp.dps = DPS
a, La = E.a, E.La
FMAP = {'L': 'lnx/x', 'W': '1/x'}
PIECES = {'33': [(3, 3)], '22': [(4, 2), (2, 4)]}
NU = {k: sp.nsimplify(v.subs(CI.D, 4)) for k, v in CI.NU_CORR.items()}
EXPECTED = {('II', 'R'): sp.Rational(-265, 6), ('II', 'canonical'): sp.Rational(5, 2),
            ('III', 'canonical'): 0, ('III', 'R3'): 0, ('III', 'R2'): sp.Rational(797, 72),
            ('I', 'V5'): sp.Rational(161, 60), ('I', 'V5b'): sp.Rational(-277, 180)}   # from check_corrected.py


def exact_row(row):
    lab, st, nb, nl, coef = row
    tot = 0
    for (p, K) in PIECES[st]:
        g = sum(c*E.S(K, FMAP[f]) for f, c in coef.items() if f != 'W2')
        tot += a**(p - 2)*E.Dop_n(sp.expand(g), nb)
    return sp.expand(tot)


def exact_total(table, rep):
    rows = CI.no_nabla_rows(CI.TABLES_CORR[table][rep])
    tot = sum(exact_row(r) for r in rows)
    c22 = sum(r[4].get('W2', 0) for r in rows if r[1] == '22')
    tot += c22*(-2*(La - 1 + 1/a))
    return sp.expand(NU[table]*tot), rows


if __name__ == '__main__':
    avals = [mp.mpf(10)**e for e in (2, 4, 6, 10, 20)]
    ok = True
    TOT = {}
    for (t, rep), c in EXPECTED.items():
        tot, rows = exact_total(t, rep)
        TOT[(t, rep)] = tot
        rem = [abs(E.numeric(tot, av, DPS) - mp.mpf(sp.N(c, DPS))) for av in avals]
        sc = [rem[i]*avals[i]/mp.log(avals[i])**2 for i in range(len(avals))]
        good = sc[-1] < 10 and rem[-1] < mp.mpf(10)**-15
        ok &= good
        print(f"Table {t}' [{rep}]: constant {c};  |Total - c| at a = 1e2,1e4,1e6,1e10,1e20: "
              f"{[mp.nstr(r, 3) for r in rem]}")
        print(f"      x a/ln^2 a: {[mp.nstr(v, 3) for v in sc]}  -> {'OK' if good else 'FAIL'}")
    # (iii) representation differences of the EXACT Totals at small and large a (contact terms -> constants)
    small = [mp.mpf(2), mp.mpf(5), mp.mpf(10)**2, mp.mpf(10)**6]
    for (t, r1, r2) in (('II', 'R', 'canonical'), ('III', 'R3', 'canonical'), ('III', 'R2', 'canonical'),
                        ('I', 'V5', 'V5b')):
        cst = EXPECTED[(t, r1)] - EXPECTED[(t, r2)]
        dev = [abs(E.numeric(TOT[(t, r1)] - TOT[(t, r2)], av, 120) - mp.mpf(sp.N(cst, 120))) for av in small]
        mp.mp.dps = DPS
        good = max(dev) < mp.mpf(10)**-60
        ok &= good
        print(f"exact difference Table {t}' {r1} - {r2} = {cst} at a = 2, 5, 1e2, 1e6: deviations "
              f"{[mp.nstr(d_, 2) for d_ in dev]}  -> {'constant for all a' if good else 'FAIL'}")
    # (ii) one growing row, for contrast
    r = CI.no_nabla_rows(CI.TABLE_II_CORR['R'])[6]
    ex = exact_row(r)
    vals = [E.numeric(ex, av, DPS) for av in avals[2:]]
    print(f"row {r[0]} of Table II' [R] alone: values at a = 1e6, 1e10, 1e20: {[mp.nstr(v, 6) for v in vals]}"
          f"  (grows like (22/3) a ln a - (131/6) a)")
    pred = [av*(mp.mpf(22)/3*mp.log(av) - mp.mpf(131)/6) for av in avals[2:]]
    print(f"      ratio to (22/3) a ln a - (131/6) a: {[mp.nstr(vals[i]/pred[i], 12) for i in range(3)]}")
    print("OK: every corrected Total tends to its constant; no growing term" if ok else "FAIL")
