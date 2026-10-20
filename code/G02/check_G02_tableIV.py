"""check_G02_tableIV.py -- G02 part (b) and the comparison (a) <-> (b): Table IV of Paper A, pointwise at D = 4.

Paper A = arXiv:1409.7753v2.  Inputs: Table IV p. 16 (read at 400 dpi); the Totals of Tables IX-XIX pp. 22-27
(read at 300 dpi); the nonlocal parts of (112)-(114) p. 13; the operators (80)-(90) p. 10; (62) p. 8; (91) p. 10;
(129) p. 17.  Ledger corrections used for the variants: T09-2 ((A.114') = (106) applied to all of (113)), T07-1
(Table XVI Total as recomputed by T08), T08-1 (f_eps1 > +9/32 ln y, f_zeta > -1/32 ln y, units H^4/pi^4).

Purpose
    Part (a) (check_G02_direct.py) shows that the CC-CC 3-point kernel vanishes exactly at x != x', D = 4.
    Here the right-hand side of the paper's claim is evaluated at the same three points:
        S = sum_{r=1..13} O_r[g_r]   (units kappa_t^2 H^4/(4 pi)^4 = kappa_t^2 U),
    and -iM^2_3pt|nonlocal = c * kappa_t^2 U * S with c = -1 (eq. (91) normalization), +1 ('+Table IV' in (129))
    or -4 (ledger T04-1 and T11-5).  Since (a) = 0, any nonzero S is a residual that no constant (normalization
    or sign) can remove.
Method
    Operators applied literally in Cartesian conformal coordinates with exact rational-function arithmetic
    (FieldOps, see g02lib.py and check_engine.py).  Values are exact: P ln(y0/4) + Q with rationals P, Q.
Variants
    V0   printed Table IV;
    V1   rows assembled here from the PRINTED Totals with the recomposed (A.114') (T12 variant 'recomposed (114)');
    V1u  printed Totals with the form T1+T2+T3 (T12: the form behind the printed table) -> must equal V0;
    V1p  printed Totals with (114) exactly as printed (extra reading);
    V2   corrected Totals (T07-1) with (A.114'), without the T08-1 logarithms;
    V3   V2 + T08-1 logarithms (= T12's corrected Table IV, booking V5);
    V3T  T12's corrected rows as transcribed from its result box -> must equal V3;
    LOO  V3 with one correction undone: T09-2 (form 'used'), T07-1 (printed XVI Total), T08-1 (= V2).
    DIR  sum_X (aa')X[f_X] with f_X = Total_X(y) at D = 4 directly, no localization (printed; corrected + logs).
Further checks
    (att)  attribution of the printed failure: S(V0) = [V0-V1] + [V1-V2] + [V2-V3] + S(V3);
    (cf)   T12/T08 closed forms in (y, u) for S(V1), S(V0) - S(V1) and S(V2), evaluated with this engine;
    (inv)  inverse problem: with every other printed Total fixed, solve S = 0 for the D = 4 coefficients of
           Table XVI (1/y^2, 1/y) and the two logarithms (eps1, zeta);
    (rank) all 55 D = 4 coefficients (11 operators x {1/y^4, 1/y^3, 1/y^2, 1/y, ln y}) free: rank of the linear
           map to S over 40 points; which single coefficients are invisible (none expected).
Expected
    V0, V1, V1p, V2 and the three LOO variants nonzero; V1u = V0; V3 = V3T = 0 exactly; DIR(printed) = V1,
    DIR(corrected) = 0; (inv) returns the ledger values; closed forms agree.
Runtime: about 2-3 minutes (one process).
"""
import random
import time
import sympy as sp
from sympy import QQ
from sympy.polys.matrices import DomainMatrix
import mpmath as mp
import g02lib as L

R = sp.Rational
T0 = time.time()
F = L.FieldOps()
PTS = list(L.POINTS)


def val(P, Q, p):
    return L.logval(P, Q, L.point_yu(p)[2])


def show(name, rows=None, PQ=None, note=''):
    """Evaluate a variant at the three points; print S (30 digits), cancellation ratio rho = |S|/max_r|O_r g_r|."""
    out = {}
    print('%s %s' % (name, note))
    for p in PTS:
        if rows is not None:
            P, Q, per = L.eval_rows(F, rows, p)
            mx = max(abs(val(pp, qq, p)) for (_, pp, qq) in per)
        else:
            P, Q = PQ[p]
            mx = None
        v = val(P, Q, p)
        out[p] = (P, Q)
        rho = (abs(v)/mx) if mx else None
        print('   %s: S = %s   exact zero: %s%s' % (p, L.num(v), P == 0 and Q == 0,
                                                  ('   rho = %s' % L.num(rho, 4)) if rho is not None else ''))
    return out


print('G02 part (b): Table IV of Paper A at D = 4, x != x\' (units kappa_t^2 H^4/(4 pi)^4); H = %s' % L.H)
for p in PTS:
    a, ap, y0, u0 = L.point_yu(p)
    print('   %s: a = %s, a\' = %s, y = %s, x = y/4 = %s, u = %s' % (p, a, ap, L.num(y0, 12), L.num(y0/4, 12), L.num(u0, 12)))
print()

# ------------------------------------------------------------------------------------------- variants
tot_p = L.totals_D4('printed')
tot_cn = L.totals_D4('corrected_nolog')
tot_c = L.totals_D4('corrected')
rows = {
    'V0': L.TABLE_IV_PRINTED,
    'V1': L.assemble_rows(tot_p, 'A114p'),
    'V1u': L.assemble_rows(tot_p, 'used'),
    'V1p': L.assemble_rows(tot_p, 'printed'),
    'V2': L.assemble_rows(tot_cn, 'A114p'),
    'V3': L.assemble_rows(tot_c, 'A114p'),
    'V3T': L.TABLE_IV_T12,
    'LOO-T09-2': L.assemble_rows(tot_c, 'used'),
    'LOO-T07-1': L.assemble_rows({**tot_c, 'eps1': tot_p['eps1'][:4] + [tot_c['eps1'][4]]}, 'A114p'),
}
print('Row bookkeeping (exact): V1u == V0: %s ; V3 == V3T (T12 corrected rows): %s' % (rows['V1u'] == rows['V0'], rows['V3'] == rows['V3T']))
print('Rows of V1 (printed Totals + (A.114\')) that differ from the printed table:',
      [k for k in rows['V0'] if rows['V1'][k] != rows['V0'][k]])
print('Rows of V3 (corrected) that differ from the printed table:', [k for k in rows['V0'] if rows['V3'][k] != rows['V0'][k]])
print()

labels = {
    'V0': '(printed Table IV)',
    'V1': '(printed Totals, recomposed (A.114\') = T12 variant, T09-2 only)',
    'V1u': '(printed Totals, form T1+T2+T3)',
    'V1p': '(printed Totals, (114) as printed)',
    'V2': '(corrected Totals T07-1, (A.114\'), no T08-1 logs)',
    'V3': '(corrected Totals + T08-1 logs + (A.114\') = T12 corrected table)',
    'V3T': '(T12 corrected rows, transcribed)',
    'LOO-T09-2': '(V3 but form T1+T2+T3 instead of (A.114\'))',
    'LOO-T07-1': '(V3 but printed Table XVI Total)',
}
S = {}
for k in rows:
    S[k] = show(k, rows=rows[k], note=labels[k])
print()

# direct route
dir_p = {p: L.eval_direct(F, tot_p, p) for p in PTS}
dir_c = {p: L.eval_direct(F, tot_c, p) for p in PTS}
S['DIR-printed'] = show('DIR-printed', PQ=dir_p, note='(sum_X (aa\')X[Total_X(y)], printed Totals, no localization)')
S['DIR-corrected'] = show('DIR-corrected', PQ=dir_c, note='(same, corrected Totals + T08-1 logs)')
print('   DIR-printed == V1 exactly at all points: %s' % all(S['DIR-printed'][p] == S['V1'][p] for p in PTS))
print()

# ------------------------------------------------------------------------- comparison with part (a)
print('Comparison with part (a): (a) = 0 exactly at P1, P2, P3 (check_G02_direct.py).')
print('   kernel (b) = c * kappa_t^2 U * S; residual (b) - (a) = (b); no constant c can make a nonzero S vanish.')
print('   %-10s %-6s %-36s %-36s %-36s' % ('variant', 'point', 'c = -1 (eq. 91)', 'c = +1 (eq. 129 as printed)', 'c = -4 (T04-1)'))
for k in ('V0', 'V1', 'V2', 'V3'):
    for p in PTS:
        v = val(*S[k][p], p)
        print('   %-10s %-6s %-36s %-36s %-36s' % (k, p, L.num(-v), L.num(v), L.num(-4*v)))
print()

# ------------------------------------------------------------------------------------- attribution
print('(att) attribution of the printed failure, S(V0) = [V0-V1] + [V1-V2] + [V2-V3] + S(V3):')
for p in PTS:
    s0 = val(*S['V0'][p], p)
    d1 = s0 - val(*S['V1'][p], p)
    d2 = val(*S['V1'][p], p) - val(*S['V2'][p], p)
    d3 = val(*S['V2'][p], p) - val(*S['V3'][p], p)
    print('   %s: S(V0) = %s = %s [T09-2 assembly] + %s [T07-1] + %s [T08-1 logs] + %s'
          % (p, L.num(s0, 20), L.num(d1, 20), L.num(d2, 20), L.num(d3, 20), L.num(val(*S['V3'][p], p), 5)))
    print('       ratios S(V0)/[T08-1 part] = %s, S(V0)/S(V1) = %s' % (L.num(s0/d3, 12), L.num(s0/val(*S['V1'][p], p), 12)))
print()

# ------------------------------------------------------------------------- T12 / T08 closed forms
print('(cf) closed forms of T12 (Sec. "decisive test") and T08 output (2), in units (aa\')^3 H^4 U, vs this engine:')
mx = 0
for p in PTS:
    a, ap, y0, u0 = L.point_yu(p)
    mq = lambda r: mp.mpf(sp.Rational(r).p)/sp.Rational(r).q
    norm = mq((a*ap)**3*L.H**4)
    s1 = mq((-16*(9*y0**3 - 14*y0**2 + 160*y0 + 960) + 32*u0*(9*y0**2 + 88*y0 + 288) - 768*u0**2)/y0**4)
    e1 = val(*S['V1'][p], p)/norm - s1
    yq = mq(y0)
    dPT = mq(R(48, 5) - R(36, 5)*u0)*(2*yq*mp.log(yq/4) - 3*yq - 8)/yq**2      # T12: S(V1) - S(V0)
    e2 = (val(*S['V1'][p], p) - val(*S['V0'][p], p))/norm - dPT
    s2 = mq(-16*(48*u0**2 - 18*u0*y0**2 + 16*u0*y0 - 192*u0 + 9*y0**3 + 34*y0**2 - 32*y0 + 192)/y0**4)
    e3 = val(*S['V2'][p], p)/norm - s2
    mx = max(mx, abs(e1), abs(e2), abs(e3))
    print('   %s: S(V1)/norm = %s ; S(V2)/norm = %s ; |differences| = %s, %s, %s'
          % (p, L.num(val(*S['V1'][p], p)/norm, 20), L.num(val(*S['V2'][p], p)/norm, 20),
             L.num(abs(e1), 3), L.num(abs(e2), 3), L.num(abs(e3), 3)))
print('   max |difference| = %s' % L.num(mx, 3))
print()

# ------------------------------------------------------- 40 extra spacelike points (common x', seeded)
random.seed(20261019)
extra = {}
while len(extra) < 40:
    a = R(random.randint(2, 30), 10)
    dx = tuple(R(random.randint(-30, 30), 10) for _ in range(3))
    L.POINTS['E%d' % len(extra)] = (a, dx)
    _, _, y0, _ = L.point_yu('E%d' % len(extra))
    if y0 > R(1, 10) and a != L.APRIME:
        extra['E%d' % len(extra)] = y0
    else:
        del L.POINTS['E%d' % len(extra)]

# --------------------------------------------------------------------------------- inverse problem
print('(inv) inverse problem: all other printed Totals fixed; unknowns = Table XVI (1/y^2, 1/y) and the ln y')
print('      coefficients of eps1 and zeta (units U); equations S_direct = 0 (ln part and rational part).')
print('      All four unknown images are rational (no ln y), so each point gives one non-trivial equation;')
print('      P1-P3 alone leave a one-parameter family, so the extra points E0-E2 are added.')
u1, u2, u3, u4 = sp.symbols('u1:5')
base_tot = {**tot_p, 'eps1': [0, 0, 0, 0, 0], 'zeta': [0, 0, 0, 0, 0]}
unk_cols = [('eps1', 2), ('eps1', 3), ('eps1', 4), ('zeta', 4)]
for label, plist in (('P1-P3', PTS), ('P1-P3 + E0-E2', PTS + ['E0', 'E1', 'E2'])):
    eqs = []
    A4 = []
    for p in plist:
        P0, Q0 = L.eval_direct(F, base_tot, p)
        bv = L.direct_basis_values(F, p)
        for part in (0, 1):
            row = [bv[c][part] for c in unk_cols]
            eqs.append((P0, Q0)[part] + sum(cf*uu for cf, uu in zip(row, (u1, u2, u3, u4))))
            A4.append(row)
    rank4 = sp.Matrix(A4).rank()
    sol = sp.linsolve(eqs, [u1, u2, u3, u4])
    print('      %s: rank of the 4 unknown columns = %d; solution (units U): %s' % (label, rank4, sol))
ledger_U = (R(-512, 5), R(-168), R(72), R(-8))
sol_t = list(sol)[0] if len(sol) == 1 else None
print('      unique solution = ledger values (-512/5, -168, 72, -8) in U, i.e. (-2/5, -21/32, 9/32, -1/32) in H^4/pi^4:',
      sol_t is not None and all(sp.simplify(a - b) == 0 for a, b in zip(sol_t, ledger_U)))
print('      printed values in U: (768/5, 216, 0, 0)')
print()

# ------------------------------------------------------------------------------------- rank analysis
print('(rank) all 55 D = 4 Total coefficients free; linear map to S at 40 spacelike points (ln and rational parts):')
cols = [(X, j) for X in L.OPNAMES for j in range(5)]
Mrows = []
for p in extra:
    bv = L.direct_basis_values(F, p)
    Mrows.append([bv[c][0] for c in cols])
    Mrows.append([bv[c][1] for c in cols])
M = DomainMatrix([[QQ(int(v.p), int(v.q)) for v in row] for row in Mrows], (len(Mrows), len(cols)), QQ)
rk = M.rank()
print('      matrix %d x %d, rank = %d, null space dimension = %d' % (len(Mrows), len(cols), rk, len(cols) - rk))
zero_cols = [c for k, c in enumerate(cols) if all(r[k] == 0 for r in Mrows)]
print('      basis images that vanish identically (single coefficients invisible to the test): %s' % zero_cols)
vec_c = [tot_c[X][j] for (X, j) in cols]
vec_p = [tot_p[X][j] for (X, j) in cols]
Mv_c = [sum(r[k]*vec_c[k] for k in range(len(cols))) for r in Mrows]
Mv_p = [sum(r[k]*vec_p[k] for k in range(len(cols))) for r in Mrows]
print('      corrected Totals + logs are in the kernel (S = 0 at all 40 points): %s' % all(v == 0 for v in Mv_c))
print('      printed Totals are in the kernel: %s' % all(v == 0 for v in Mv_p))
# trivial redundancies gamma3 = 2 gamma1 + gamma2 and eps3 = 2 eps1 + eps2: 10 null vectors
triv = 0
for (X3, X1, X2) in (('gamma3', 'gamma1', 'gamma2'), ('eps3', 'eps1', 'eps2')):
    for j in range(5):
        v = [0]*len(cols)
        v[cols.index((X3, j))] = 1
        v[cols.index((X1, j))] = -2
        v[cols.index((X2, j))] = -1
        triv += all(sum(r[k]*v[k] for k in range(len(cols))) == 0 for r in Mrows)
print('      of which trivial (gamma3 = 2 gamma1 + gamma2, eps3 = 2 eps1 + eps2): %d; non-trivial: %d'
      % (triv, len(cols) - rk - triv))
# cross-check of the rank in the (y, u) reduction (Box f(y) = H^2 Lf, Lap f = aa'H^2 Mf; T12's reduction, used here
# only as an independent count): images {L^2 f, Lf, uLf, f, uf, (2+u)f, uMLf, Mf, uMf, (2+u)Mf, M^2 f}
yv, uv, lg = sp.symbols('yv uv lg')
dy = lambda f: sp.diff(f, yv) + sp.diff(f, lg)/yv
Ly = lambda f: sp.expand((4*yv - yv**2)*dy(dy(f)) + 4*(2 - yv)*dy(f))
My = lambda f: sp.expand(4*(yv + uv - 2)*dy(dy(f)) + 6*dy(f))
yops = [lambda f: Ly(Ly(f)), Ly, lambda f: uv*Ly(f), lambda f: f, lambda f: uv*f, lambda f: (2 + uv)*f,
        lambda f: uv*My(Ly(f)), My, lambda f: uv*My(f), lambda f: (2 + uv)*My(f), lambda f: My(My(f))]
polys = [sp.Poly(sp.expand(op(b)*yv**8), yv, uv, lg) for op in yops for b in (yv**-4, yv**-3, yv**-2, yv**-1, lg)]
monos = sorted(set(m for pp in polys for m in pp.monoms()))
rk_yu = sp.Matrix([[pp.coeff_monomial(m) for m in monos] for pp in polys]).rank()
print('      cross-check in the (y, u) reduction: %d monomials, rank = %d' % (len(monos), rk_yu))
# T12-1 relation zeta[f] = gamma1[P^2 f] + gamma2[Q P f] + eps2[Q f] (P = 4(y-2)d^2 + 6d, Q = 4 d^2, D = 4),
# i.e. M^2 f = P^2 f + u Q P f + u M Q f, for the five basis functions (one source of non-trivial null directions)
Py = lambda f: sp.expand(4*(yv - 2)*dy(dy(f)) + 6*dy(f))
Qy = lambda f: sp.expand(4*dy(dy(f)))
zrel = [sp.simplify(My(My(b)) - Py(Py(b)) - uv*Qy(Py(b)) - uv*My(Qy(b))) for b in (yv**-4, yv**-3, yv**-2, yv**-1, lg)]
print('      T12-1 zeta relation in (y, u), residuals for the five basis functions: %s' % zrel)
for p in extra:
    del L.POINTS[p]
print()

ok = (all(S['V3'][p] == (0, 0) for p in PTS) and all(S['DIR-corrected'][p] == (0, 0) for p in PTS)
      and all(S[k][p] != (0, 0) for k in ('V0', 'V1', 'V1p', 'V2', 'LOO-T09-2', 'LOO-T07-1') for p in PTS)
      and rows['V1u'] == rows['V0'] and rows['V3'] == rows['V3T'])
print('RESULT (b): printed Table IV and every partially corrected variant are nonzero at x != x\'; the fully corrected')
print('            Table IV (T12, V5) and the direct corrected sum vanish exactly, as (a) does:', ok)
print('runtime %.1f s' % (time.time() - T0))
