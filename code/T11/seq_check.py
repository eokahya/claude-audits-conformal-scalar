"""seq_check.py -- T11 sequential pass: independent re-derivation of Tables I-III, d1-d6, the H^3 a d0 term and the
signs of (123), from the CORRECTED inputs of the ledger.

Paper A = Boran, Kahya, Park, arXiv:1409.7753v2.  Ledger items used (corrections ledger of the sequential pass):
  T04-1  overall factor of (26)/(91): -4 kappa~^2 instead of -kappa~^2 (sign as printed)        -> NORM91 = 4
  T07-1 / T08 (corrected outputs)  Table XVI (eps1) Total: (1/y)^(D-2) coefficient
         (D^4-12D^3+4D^2+24D-32)/(64(D^2-1)) U instead of (D^4+12D^3-24D^2-20D+16)/(64(D^2-1)) U
  T08    all other Totals of Tables IX-XIX as printed (Table XII third term read literally with Gamma(D/2)^2)
  T09-1  local part of (114) with Box^2/H^4
  T10-4..T10-6  counterterm vertices (V[P2] = H^2 d^2), allowed structures, insertion sign (vertices added)
The localisation inputs (112)-(114) (local parts) are as printed (T09).

Method (independent of derived.py and of the printed (115)-(116)):
 (1) BLOCKS.  For every term a^p a'^q H^h (nabla^2)^l Box^j of the operators (80)-(90) and every power m of Box/H^2
     in the local parts of (112)-(114), the localised kernel is  a^s (nabla^2)^l Box^(j+m) [a^n delta^D(x-x')]  with
     s = p+D/2-1, n = q-D/2-1 (a' commutes with Box_x; a'^t delta = a^t delta).  The kernel O_x[g delta] acts on a
     test function psi(x') as O[g psi]; we take psi = f(tau) e^{ik.x} (tau = -eta, a = 1/(H tau)), build Box from (62)
     and differentiate directly.  The result is decomposed into S1..S9 =
       a^2 Box^2, H^2 a^2 Box, H^4 a^2, H^2 Lap, H a d0 Box, H^3 a d0, Lap Box, a^-2 Lap^2, H a^-1 d0 Lap
     (all acting on delta^D) by matching coefficients of f^(j) k2^l tau^r (linear solve, symbolic D, H = 1).
 (2) SYMMETRIC SPACE.  O delta^D is x<->x' symmetric iff O equals its formal transpose; solved for sum x_c S_c.
 (3) ROWS.  T_X^c = 4/(D-2)^2 sum_terms coef sum_P C_X^P sum_m l_{P,m} [block]_c   (unit U of the tables, no kappa~^2;
     N*K = 4/(D-2)^2 U).  Computed for: V4 = printed Totals, V5 = T08 corrected Totals, V5b = T08's equivalent
     booking (Table XVI as printed, the correction carried by gamma1, gamma2).
 (4) Table I again from the constant mode (eigenvalues only).
 (5) d_i in the format of (123), -iM^2_reg = -i kappa^2 sum_i d_i S_i + ...: d_i = (kt^2/k^2) NORM91 Gamma(D/2)/((D-4)(D-3))
     sum_X T_X^c (units H^(D-4)/(4 pi)^(D/2)), exact Laurent expansion at D = 4.
 (6) Booking independence (V5 versus V5b): pole parts must agree, finite parts may differ.
 (7) Table IV sign convention from two printed rows.
Expected result: see expected_output/seq_check.txt.  Runtime: about 1-2 minutes (single process).
"""
import sympy as sp

import printed_inputs as PI
import printed_targets as PT

D = PI.D
EPS = sp.Symbol('epsilon')
tau = sp.Symbol('tau', positive=True)
k2 = sp.Symbol('k2', positive=True)
F = sp.symbols('F0:5')
f = sp.Function('f')
H1 = sp.Integer(1)                       # H = 1 (every block and basis element has mass dimension 4)
a = 1 / (H1 * tau)

COLS = ['S1', 'S2', 'S3', 'S4', 'S5', 'S6', 'S7', 'S8', 'S9']
TABLE_COL = {'S3': 'H4a2', 'S1': 'a2Box2', 'S2': 'H2a2Box', 'S4': 'H2Lap', 'S5': 'Ha_d0Box', 'S6': 'H3a_d0'}


def d0(g):
    return -sp.diff(g, tau)              # d/d eta = - d/d tau


def box(g):                              # (62): Box = -a^-2 d0^2 - (D-2) H a^-1 d0 + a^-2 nabla^2, nabla^2 -> -k2
    return -a**-2 * d0(d0(g)) - (D - 2) * H1 / a * d0(g) - k2 * a**-2 * g


def lap(g):
    return -k2 * g


BASIS = {
    'S1': lambda g: a**2 * box(box(g)),
    'S2': lambda g: H1**2 * a**2 * box(g),
    'S3': lambda g: H1**4 * a**2 * g,
    'S4': lambda g: H1**2 * lap(g),
    'S5': lambda g: H1 * a * d0(box(g)),
    'S6': lambda g: H1**3 * a * d0(g),
    'S7': lambda g: lap(box(g)),
    'S8': lambda g: a**-2 * lap(lap(g)),
    'S9': lambda g: H1 / a * d0(lap(g)),
}


def to_symbols(expr):
    """replace f^(j)(tau) by F_j and return an expanded expression"""
    e = sp.expand(expr)
    for j in range(4, -1, -1):
        e = e.subs(sp.Derivative(f(tau), (tau, j)) if j > 0 else f(tau), F[j])
    return sp.expand(sp.powsimp(e, force=True))


BASIS_SYM = {c: to_symbols(BASIS[c](f(tau))) for c in COLS}


def coeff_dict(expr):
    """coefficients of F_j k2^l tau^r (expr must be a polynomial in these after multiplying by tau^4)"""
    P = sp.Poly(sp.expand(expr * tau**4), *F, k2, tau)
    return P.as_dict()


def decompose(expr):
    """solve expr = sum_c x_c S_c[f] for x (symbolic D); raises if not decomposable"""
    xs = sp.symbols('x1:10')
    tot = expr - sum(x * BASIS_SYM[c] for x, c in zip(xs, COLS))
    eqs = [sp.together(v) for v in coeff_dict(tot).values()]
    sol = sp.solve(eqs, xs, dict=True)
    if len(sol) != 1 or any(x not in sol[0] for x in xs):
        raise RuntimeError('decomposition failed or not unique')
    return {c: sp.factor(sp.simplify(sol[0][x])) for x, c in zip(xs, COLS)}


_cache = {}


def block(s, n, k, l):
    """a^s (nabla^2)^l Box^k [a^n psi], decomposed into S1..S9 (H = 1)"""
    key = (sp.simplify(s), sp.simplify(n), k, l)
    if key not in _cache:
        g = a**n * f(tau)
        for _ in range(k):
            g = box(g)
        for _ in range(l):
            g = lap(g)
        e = to_symbols(a**s * g)
        if e.has(sp.Pow) and any(p.exp.has(D) for p in e.atoms(sp.Pow)):
            raise RuntimeError('non-integer power of tau survived in block %s' % (key,))
        _cache[key] = decompose(e)
    return _cache[key]


# ------------------------------------------------------------------ (2) symmetric (self-transpose) space
def transpose(expr):
    """formal transpose (w.r.t. d^Dx) of O f = sum_j b_j(tau, k2) f^(j):  O^T f = sum_j (-d/dtau)^j (b_j f)"""
    out = 0
    for j in range(5):
        bj = sp.expand(expr).coeff(F[j])
        out += (-1)**j * sp.diff(bj * f(tau), tau, j)
    return to_symbols(out)


def symmetric_space():
    xs = sp.symbols('x1:10')
    O = sum(x * BASIS_SYM[c] for x, c in zip(xs, COLS))
    eqs = [sp.together(v) for v in coeff_dict(transpose(O) - O).values()]
    sol = sp.solve(eqs, xs, dict=True)[0]
    return {c: sp.factor(sol.get(x, x)) for x, c in zip(xs, COLS)}


# ------------------------------------------------------------------ inputs
LOCAL = {'D-2': {0: 16 * (D - 2)},                                   # (112), local part
         'D-1': {1: 8 / (D - 2), 0: -8},                             # (113), local part
         'D': {2: 4 / ((D - 2) * (D - 1) * D), 1: -4 / ((D - 1) * D)}}   # (114) with Box^2/H^4 (T09-1)
OPS = PI.OPERATORS                                                   # (80)-(90): (coef, p, q, j, l, h)
KT2 = PI.KT2_OVER_K2                                                 # (19)
NORM91 = 4                                                           # T04-1


def norm_totals(tot):
    return {X: {P: sp.factor(sp.simplify(sp.gammasimp(t[P] / PI.NORM))) for P in ('D', 'D-1', 'D-2')}
            for X, t in tot.items()}


V4 = norm_totals(PI.TOTALS_PRINTED)
V5 = {X: dict(v) for X, v in V4.items()}
V5['eps1'] = dict(V5['eps1'], **{'D-2': (D**4 - 12 * D**3 + 4 * D**2 + 24 * D - 32) / (64 * (D**2 - 1))})  # T07-1/T08
V5b = {X: dict(v) for X, v in V4.items()}                            # T08 check_totals.py, variant V5b
V5b['gamma1'] = {'D': (D - 2) * (D - 1) * (D**3 + 78 * D**2 - 56 * D - 192) / (32 * (D + 1)),
                 'D-1': (D - 2) * (D**5 + 61 * D**4 - 360 * D**3 + 460 * D**2 + 320 * D - 512) / (256 * (D + 1)),
                 'D-2': (D**7 + 45 * D**6 - 512 * D**5 + 2916 * D**4 - 11568 * D**3 + 13536 * D**2 + 9024 * D - 14336)
                        / (4096 * (D + 1))}
V5b['gamma2'] = {'D': -(D - 2) * (D - 1) * (9 * D**2 - 8 * D - 24) / (8 * (D + 1)),
                 'D-1': -(D - 2) * (11 * D**4 - 48 * D**3 + 59 * D**2 + 28 * D - 56) / (64 * (D + 1)),
                 'D-2': -(13 * D**7 - 125 * D**6 + 662 * D**5 - 2784 * D**4 + 5948 * D**3 - 2416 * D**2 - 6704 * D + 5568)
                        / (1024 * (D - 2) * (D + 1))}


def rows(tot):
    R = {}
    for X, terms in OPS.items():
        r = {c: 0 for c in COLS}
        for (coef, p, q, j, l, h) in terms:
            s, n = p + D / 2 - 1, q - D / 2 - 1
            for P, cP in tot[X].items():
                if cP == 0:
                    continue
                for m, lm in LOCAL[P].items():
                    b = block(s, n, j + m, l)
                    for c in COLS:
                        r[c] += 4 / (D - 2)**2 * coef * cP * lm * b[c]
        R[X] = {c: sp.factor(sp.simplify(v)) for c, v in r.items()}
    return R


def totals(R):
    return {c: sp.factor(sp.simplify(sum(R[X][c] for X in R))) for c in COLS}


def laurent(expr, order=1):
    ser = sp.expand(sp.series(sp.simplify(expr.subs(D, 4 + EPS)), EPS, 0, order).removeO())
    return {kk: sp.simplify(ser.coeff(EPS, kk)) for kk in range(-1, order)}


def d_coeffs(T, norm):
    g = sp.gamma(D / 2) / ((D - 4) * (D - 3))
    return {c: sp.simplify(KT2 * norm * g * T[c]) for c in COLS}


def table_I_constant_mode(tot):
    """Table I from eigenvalues only: Box^k a^n . 1 = E_n^k a^n (H = 1), E_n = -n(n+D-1)."""
    out = {}
    lam = {'D-2': lambda E: 16 * (D - 2),
           'D-1': lambda E: 8 * E / (D - 2) - 8,
           'D': lambda E: 4 * E**2 / ((D - 2) * (D - 1) * D) - 4 * E / ((D - 1) * D)}
    for X, terms in OPS.items():
        v = 0
        for (coef, p, q, j, l, h) in terms:
            if l:
                continue
            n = q - D / 2 - 1
            E = -n * (n + D - 1)
            for P, cP in tot[X].items():
                v += 4 / (D - 2)**2 * coef * cP * lam[P](E) * E**j
        out[X] = sp.factor(sp.simplify(v))
    return out


def main():
    print('=== (1) blocks a^s Box^k [a^n delta] from (62), decomposed into S1..S9 (no use of (115)-(116))')
    nn = {'n_c': 1 - D / 2, 'n_-': -D / 2, 'n_+': 2 - D / 2}
    for name, n in nn.items():
        for k in (1, 2):
            b = block(2 - n, n, k, 0)
            print('  %-4s k=%d :' % (name, k), {c: v for c, v in b.items() if v != 0})
    # compare with the printed (115)-(116) at the three exponents
    ok115 = True
    for n in nn.values():
        b1, b2 = block(2 - n, n, 1, 0), block(2 - n, n, 2, 0)
        p1 = {'S2': 1, 'S3': -(n**2 + n * (D - 1)), 'S6': -2 * n}
        p2 = {'S1': 1, 'S2': -2 * n * (3 * n + D - 1), 'S5': -4 * n, 'S6': 4 * n**3, 'S4': 4 * n * (n - 1),
              'S3': n**2 * (n + D - 1)**2}
        ok115 &= all(sp.simplify(b1[c] - p1.get(c, 0)) == 0 for c in COLS)
        ok115 &= all(sp.simplify(b2[c] - p2.get(c, 0)) == 0 for c in COLS)
    print('  (115), (116) as printed agree with the direct blocks at n_c, n_-, n_+:', ok115)

    print('\n=== (2) symmetric local kernels (O = O^T), general solution over S1..S9')
    sym = symmetric_space()
    print('  ', sym)

    out = {}
    for name, tot in (('V4 printed Totals', V4), ('V5 corrected (T07-1/T08)', V5), ('V5b T08 equivalent booking', V5b)):
        R = rows(tot)
        T = totals(R)
        out[name] = (R, T)

    print('\n=== (3) rows from the PRINTED Totals (V4) versus the printed Tables I-III  [new errors of this step]')
    R4, T4 = out['V4 printed Totals']
    nmis = 0
    for X in ['alpha', 'beta1', 'beta2', 'gamma1', 'gamma2', 'eps1', 'eps2', 'eps3']:
        for c, tc in TABLE_COL.items():
            pv = PT.TABLE[X].get(tc)
            if pv is None:
                continue
            dv = R4[X][c]
            same = sp.simplify(pv - dv) == 0
            if not same:
                nmis += 1
                print('  MISMATCH %-6s %-9s printed %s   derived %s   printed-derived %s'
                      % (X, tc, sp.factor(pv), dv, sp.factor(sp.simplify(pv - dv))))
    print('  entries with a mismatch:', nmis)
    for X in ['gamma3', 'delta', 'zeta']:
        assert all(v == 0 for v in R4[X].values())
    print('  gamma3, delta, zeta rows: 0 (no divergent part);  S7, S8, S9 in every row:',
          all(R4[X][c] == 0 for X in R4 for c in ('S7', 'S8', 'S9')))
    for c, tc in TABLE_COL.items():
        print('  Total %-9s printed %-70s derived %s' % (tc, sp.factor(PT.TOTAL[tc]), T4[c]))

    print('\n=== (4) Table I from the constant mode (independent of the blocks)')
    for name in out:
        tot = {'V4 printed Totals': V4, 'V5 corrected (T07-1/T08)': V5, 'V5b T08 equivalent booking': V5b}[name]
        cm = table_I_constant_mode(tot)
        same = all(sp.simplify(cm[X] - out[name][0][X]['S3']) == 0 for X in OPS)
        print('  %-28s constant mode = block route for every row: %s' % (name, same))

    print('\n=== (5) row test (T10-5): T5 = 2(D-2) T1 and T6 = (D-2) T2 - (D-2)^2 T1, every row and Total')
    for name, (R, T) in out.items():
        bad = [X for X in list(R) + ['Total'] if
               sp.simplify((T if X == 'Total' else R[X])['S5'] - 2 * (D - 2) * (T if X == 'Total' else R[X])['S1']) != 0
               or sp.simplify((T if X == 'Total' else R[X])['S6'] - (D - 2) * (T if X == 'Total' else R[X])['S2']
                              + (D - 2)**2 * (T if X == 'Total' else R[X])['S1']) != 0]
        print('  %-28s rows failing: %s' % (name, bad if bad else 'none'))
    g2 = PT.TABLE['gamma2']
    defect = sp.factor(sp.simplify(g2['H3a_d0'] - (D - 2) * g2['H2a2Box'] + (D - 2)**2 * g2['a2Box2']))
    print('  printed gamma2 row (Tables II, III): T6 - (D-2)T2 + (D-2)^2 T1 =', defect)

    print('\n=== (6) corrected rows/Totals (V5) that differ from V4  [inherited from T07-1]')
    R5, T5 = out['V5 corrected (T07-1/T08)']
    for X in R5:
        for c in COLS:
            if sp.simplify(R5[X][c] - R4[X][c]) != 0:
                print('  row %-6s %s: V5 %s   (V4 %s)' % (X, c, R5[X][c], R4[X][c]))
    for c in COLS:
        if sp.simplify(T5[c] - T4[c]) != 0:
            print('  Total %s: V5 %s   (V4 %s)' % (c, T5[c], T4[c]))
    print('  V5 Totals:')
    for c in COLS:
        print('    %s: %s   value/(D-4) at D=4: %s' % (c, T5[c], sp.simplify(sp.cancel(T5[c] / (D - 4)).subs(D, 4))
                                                    if T5[c] != 0 else 0))

    print('\n=== (7) booking independence: V5 versus V5b (Table XVI correction carried by gamma1, gamma2)')
    R5b, T5b = out['V5b T08 equivalent booking']
    for c in COLS:
        diff = sp.factor(sp.simplify(T5[c] - T5b[c]))
        pole_equal = sp.simplify((T5[c] - T5b[c]).subs(D, 4)) == 0
        print('  %s: V5-V5b = %s ; equal at D=4 (same pole): %s' % (c, diff, pole_equal))

    print('\n=== (8) d_i of (123), units H^(D-4)/(4 pi)^(D/2), -iM^2_reg = -i kappa^2 sum d_i S_i')
    for name, norm in (('V4, printed normalization (norm 1)', 1), ('V5, norm 1', 1), ('V5, corrected norm 4 (T04-1)', 4),
                       ('V5b, norm 4', 4)):
        T = T4 if name.startswith('V4') else (T5 if name.startswith('V5,') else T5b)
        dd = d_coeffs(T, norm)
        print('  ' + name)
        for c, lab in (('S1', 'd1'), ('S2', 'd2'), ('S3', 'd3'), ('S4', 'd4'), ('S5', 'd5'), ('S6', 'd6')):
            print('     %s (%s): closed %s ; Laurent %s' % (lab, c, sp.factor(dd[c]), laurent(dd[c])))
    dd = d_coeffs(T5, NORM91)
    print('  H^2 sector (V5): d6 - (D-2) d2 =', sp.simplify(dd['S6'] - (D - 2) * dd['S2']),
          ' -> -i kappa^2 d2 H^2 [a^2 Box + (D-2) H a d0] delta = -i kappa^2 d2 H^2 d^2 delta')
    print('  coefficient of i kappa^2 (H^3 a/16 pi^2) d0 delta^4 in -iM^2_reg (before counterterms):',
          laurent(-dd['S6'])[0], '  printed (123): +9/40')
    print('  with the printed Table III gamma2 entry instead (norm 4): d6 - (D-2) d2 at D=4 =',
          sp.simplify(sp.cancel(KT2 * NORM91 * sp.gamma(D / 2) / (D - 3) * 12 * (D + 2) / ((D - 2) * (D + 1))).subs(D, 4)))

    print('\n=== (9) Table IV sign convention (printed items only, D = 4, x = y/4)')
    # (112) nonlocal part at D=4, in units H^4/pi^4 * (1/y)^{D-2} coefficient:  -(1/16) B (4/y)ln x + (1/8)(4/y) ln x - (1/16)(4/y)
    # eps1 Total (printed): C = 3/5, phi = 27/32; eps3 (printed): C = 1/10, phi = -1/16 ; units H^4/pi^4 = 256 kt^2H^4/(4pi)^4 /kt^2
    U256 = 256
    lnx, inv = sp.symbols('lnx_over_x one_over_x')
    eps1 = sp.Rational(3, 5) * (sp.Rational(1, 8) * lnx - sp.Rational(1, 16) * inv) + sp.Rational(27, 32) * inv / 4
    eps3 = sp.Rational(1, 10) * (sp.Rational(1, 8) * lnx - sp.Rational(1, 16) * inv) + sp.Rational(-1, 16) * inv / 4
    rowH2Lap = sp.expand(U256 * (eps1 + 2 * eps3))
    rowLapBox = sp.expand(U256 * (sp.Rational(3, 5) + 2 * sp.Rational(1, 10)) * (-sp.Rational(1, 16)) * lnx)
    print("  +(aa')X f_X gives (aa')^2 H^2 nabla^2:", rowH2Lap, '  printed: 128/5 ln x/x + 166/(5x)')
    print("  +(aa')X f_X gives (aa')^2 nabla^2 Box:", rowLapBox, '  printed: -64/5 ln x/x')


if __name__ == '__main__':
    main()
