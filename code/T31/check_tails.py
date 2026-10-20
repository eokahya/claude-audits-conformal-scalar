"""check_tails.py -- why the a ln a and a terms of Tables VIII-X appear or vanish: large-|y| tails.

Purpose
    The closed formula of the chapter gives, for the (aa')^2(a^2+a'^2) rows of a table (weight nu),
        Total = -nu T_lam a ln a + nu (3 T_lam - T_om) a + O(ln^2 a),
        T_lam = sum_N 2^N alpha_N,   T_om = sum_N (2^N beta_N - N 2^(N-1) alpha_N),
    (alpha, beta = coefficients of ln x/x, 1/x in the row with (Box/H^2)^N).  This script checks the pointwise
    meaning: Box/H^2 -> -(y^2 d_y^2 + 4 y d_y) at large |y|, with eigenvalue 2 on 1/y, so that
        sum_N [alpha_N B^N(ln x/x) + beta_N B^N(1/x)] = T_lam ln x/x + T_om /x + O(ln y / y^2),
    i.e. T_lam and T_om are the ln y/y and 1/y tails of the (aa')^2(a^2+a'^2) part (rows without nabla^2) of the
    kernel.  It evaluates the tails directly (series of the exact canonical form at large y) for the printed
    Tables I-III and for every corrected representation, and compares with T_lam, T_om from the closed formula.
    It also shows that the printed Table I tail T_lam = 18/5 is exactly the T09-2 artifact (printed minus V5
    rows 7, 8 = -(9/5) h at N = 1 and +(9/5) h at N = 0, h = (1 - 2 ln x)/x).
Expected result: direct tails = closed-formula tails for all tables; corrected tables: T_lam = T_om = 0.
Runtime: about 3 s.
"""
import sympy as sp
import printed_inputs as PI
import corrected_inputs as CI

y = sp.Symbol('y', positive=True)
x = y/4
BASIS = {'L': sp.log(x)/x, 'W': 1/x}


def B(f):
    return sp.expand((4*y - y**2)*sp.diff(f, y, 2) + 4*(2 - y)*sp.diff(f, y))


def family22(rows):
    """sum over (aa')^2(a^2+a'^2) rows without nabla^2 of coef * B^N f   (Phi_ps of these rows)"""
    tot = 0
    for (N, coef) in rows:
        f = sum(c*BASIS[k] for k, c in coef.items() if k in BASIS)
        for _ in range(N):
            f = B(f)
        tot += f
    return sp.expand(tot)


def tails_direct(expr):
    """coefficients (T_lam, T_om) with expr = T_lam ln x/x + T_om/x + O(ln y/y^2) at large y"""
    t = sp.Symbol('t', positive=True)          # t = 1/y
    e = sp.expand(expr.subs(y, 1/t))
    ser = sp.series(e, t, 0, 2).removeO()       # terms t^1 (ln t) and t^1
    ser = sp.expand(sp.expand_log(ser, force=True))
    c_lnt = ser.coeff(t, 1).coeff(sp.log(t), 1)
    c_t = sp.expand(ser.coeff(t, 1) - c_lnt*sp.log(t))
    # T_lam ln x/x + T_om/x = 4 T_lam (ln y - ln 4)/y + 4 T_om/y ;  ln y = -ln t
    T_lam = sp.nsimplify(-c_lnt/4)
    T_om = sp.nsimplify(sp.simplify((c_t + 4*T_lam*sp.log(4))/4))
    return T_lam, T_om


def tails_formula(rows):
    TL = sum(2**N*c.get('L', 0) for N, c in rows)
    TW = sum(2**N*c.get('W', 0) - (N*2**(N - 1)*c.get('L', 0) if N > 0 else 0) for N, c in rows)
    return sp.nsimplify(TL), sp.nsimplify(TW)


def printed_rows(t):
    m = {'lnx/x': 'L', '1/x': 'W'}
    return [(N, {m[k]: v for k, v in coef.items() if k in m}) for (n, lab, E, N, coef) in PI.ROWS[t] if E == '22']


def corrected_rows(t, rep):
    return [(r[2], r[4]) for r in CI.no_nabla_rows(CI.TABLES_CORR[t][rep]) if r[1] == '22']


if __name__ == '__main__':
    ok = True
    cases = [(f"printed Table {t}", printed_rows(t)) for t in ('I', 'II', 'III')]
    for t, reps in CI.TABLES_CORR.items():
        for rep in reps:
            cases.append((f"corrected Table {t}' [{rep}]", corrected_rows(t, rep)))
    for name, rows in cases:
        fam = family22(rows)
        d = tails_direct(fam)
        f = tails_formula(rows)
        same = (sp.simplify(d[0] - f[0]) == 0 and sp.simplify(d[1] - f[1]) == 0)
        ok &= same
        print(f"{name:34s} tails direct (T_lam, T_om) = {d};  closed formula = {f};  agree: {same}")
    # T09-2 artifact
    h_rows = [(1, {'L': sp.Rational(18, 5), 'W': sp.Rational(-9, 5)}),
              (0, {'L': sp.Rational(-18, 5), 'W': sp.Rational(9, 5)})]
    TL, TW = tails_formula(h_rows)
    print(f"printed Table I minus V5 (rows 7, 8: -(9/5) h at N = 1, +(9/5) h at N = 0): tails ({TL}, {TW})"
          f" -> raw a-terms a[{-TL} ln a + {3*TL - TW}];  x 1/144: a[{-TL/144} ln a + {(3*TL - TW)/144}]"
          f"  (= printed Table VIII Total)")
    print("ALL TAILS AGREE" if ok else "MISMATCH")
