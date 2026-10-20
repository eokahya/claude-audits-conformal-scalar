"""derived.py -- T20 derived targets and assemble(inputs).

Purpose
    Recomputes the T20 targets from the printed inputs (printed_inputs.INPUTS):
      * the rows f(1A), f(7A), f(2A) of Tables XXVIII-XXXI, from the hand derivation in the
        T20 notes (identities (B.85)/(B.86)/(B.89), the three-derivative identity (B.121),
        (B.127), (B.55) and (B.74));
      * the exact (u, y) expansion of the normal parts of the (2A) and (B) terms of (B.104),
        by the chain rule with ABSTRACT F, A, B (sympy, general D):
            term / (pref (aa')^(D/2+1) H^4) = P0(y) + u P1(y) + u^2 P2(y),  u = (a^2+a'^2)/(aa');
      * the rows f(B): (i) a canonical decomposition {zeta, eps1, gamma1} computed from the exact
        P's alone; (ii) the minimal correction of the printed (B) set (printed zeta, delta, eps2,
        eps3, gamma3 rows kept; eps1 and gamma1 rows recomputed); same for (2A) (printed rows
        kept except eps1/gamma1).
      * the sign of (B.130) implied by (B.129) and the rows.
    assemble(inputs) returns everything as a dict, so that corrected inputs (e.g. other
    prefactors of the terms of (B.104), or a different sign convention for (B.130)) can be
    propagated by calling assemble again.
Equations checked: (B.121)-(B.130), rows (1A), (2A), (7A), (B) of Tables XXI-XXXI.
Method: sympy (exact).  Expected result: see expected_output/derived.txt.  Runtime ~10 s.
"""
import sympy as sp
import rowcalc as rc
import printed_inputs as PI

D = sp.Symbol('D')
r = PI.r


# ------------------------------------------------------------------ hand-derived base rows
def base_rows():
    """rows of the operator expressions with unit prefactor (see notes):
       O1 = d_i[d_i iDcf (Lap+Lap') A],  O2 = d_i[d_i iDcf (d0^2+d0'^2) A],
       O7 = d_i[d_j iDcf d'_i d'_j A] + d'_i[d'_j iDcf d_i d_j A]   (normal parts)"""
    O1 = {'eps1': [r(4 * (D - 1), 0, 1, 0, 1, 1, 'A'), r(-4 * (D + 1), 0, 2, 0, 1, 2, 'A')],
          'zeta': [r(2, 0, 2, 0, 0, 2, 'A'), r(-2, 0, 3, 0, 0, 3, 'A')]}
    O7 = {'eps1': [r(4, 0, 1, 0, 1, 1, 'A'), r(-4 * (D + 1), 0, 2, 0, 1, 2, 'A')],
          'zeta': [r(2, 0, 2, 0, 0, 2, 'A'), r(-2, 0, 3, 0, 0, 3, 'A')]}
    O2 = {'delta': [r(1, 0, 3, 0, 0, 3, 'A'), r(-1, 0, 2, 0, 0, 2, 'A')],
          'zeta': [r(-2, 0, 3, 0, 0, 3, 'A'), r(2, 0, 2, 0, 0, 2, 'A'),
                   r(-(D - 2) / 2, 0, 4, 0, 0, 3, 'A'), r((D - 2) / 2, 0, 3, 0, 0, 2, 'A')],
          'eps3': [r(D - 2, 1, 2, 0, 0, 3, 'A'), r(-(D - 2), 1, 1, 0, 0, 2, 'A')],
          'eps1': [r((D - 2) * (D - 1), 0, 3, 0, 0, 3, 'A'), r(-(D - 2) * (D - 1), 0, 2, 0, 0, 2, 'A'),
                   r(4, 0, 1, 0, 1, 1, 'A'), r(-12, 0, 2, 0, 1, 2, 'A')],
          'eps2': [r(2, 1, 1, 0, 1, 1, 'A'), r(-4, 0, 1, 0, 1, 1, 'A'), r(-2, 0, 2, 0, 1, 1, 'A'),
                   r(2, 0, 3, 0, 1, 2, 'A'), r(-4, 1, 2, 0, 1, 2, 'A'), r(8, 0, 2, 0, 1, 2, 'A')]}
    return {k: {op: rc.from_list(v) for op, v in O.items()} for k, O in
            [('1A', O1), ('7A', O7), ('2A', O2)]}


# ------------------------------------------------------------------ exact (u,y) expansion
def exact_P(which, Dsym=D):
    """Exact P0, P1, P2 (rows with n = 0) of the unit-prefactor operator expressions
       O2 = d_i[d_i iDcf (d0^2+d0'^2) A]   (which='2A')
       OB = sum of the four B structures of (B.104)  (which='B')
       O1, O7 as checks ('1A', '7A').  Chain rule with abstract F, A, B; radial form of
       the spatial derivatives (d_i f d_i g = f_r g_r, d_i(f d_i g) = f_r g_r + f Lap_r g)."""
    H = sp.Symbol('H', positive=True)
    a, ap, rr, Y = sp.symbols('a ap r Y', positive=True)
    Dp = sp.Symbol('Dp')
    yt = H * a * Y - 2 * H * (a - ap)          # d_0 y
    ytp = H * ap * Y + 2 * H * (a - ap)        # d'_0 y
    yr = 2 * a * ap * H**2 * rr                # d_r y

    def Dt(e):
        return sp.diff(e, a) * H * a**2 + sp.diff(e, Y) * yt

    def Dtp(e):
        return sp.diff(e, ap) * H * ap**2 + sp.diff(e, Y) * ytp

    def Dr(e):
        return sp.diff(e, rr) + sp.diff(e, Y) * yr

    lapr = lambda g: Dr(Dr(g)) + (Dp - 2) / rr * Dr(g)
    dotr = lambda f, g: Dr(f) * Dr(g)
    divr = lambda f, g: dotr(f, g) + f * lapr(g)
    Ff, Af, Bf = sp.Function('F'), sp.Function('A'), sp.Function('B')
    X = (a * ap)**(Dp / 2 - 1) * Ff(Y)
    if which == '2A':
        Ax = Af(Y)
        D0A = Dt(Dt(Ax)) + Dtp(Dtp(Ax))
        T = lapr(X) * D0A + dotr(X, D0A)          # d_i[d_i X D0A]
    elif which == 'B':
        Bx = Bf(Y)
        W, V = Dtp(Bx), Dt(Bx)
        # B1 = d0[d_i X d'_i W]= -d0[X_r W_r]; B3 = d_i[d0X d'_i W] = -div(d0X, W);
        # B2 = d0'[d'_i X d_i V] = -d0'[X_r V_r]; B4 = d'_i[d'_0X d_i V] = -div(d0'X, V)
        T = -Dt(dotr(X, W)) - divr(Dt(X), W) - Dtp(dotr(X, V)) - divr(Dtp(X), V)
    elif which == '1A':
        Ax = Af(Y)
        T = 2 * (dotr(X, lapr(Ax)) + lapr(X) * lapr(Ax))   # 2 d_i[d_i X Lap A]
    elif which == '7A':
        raise NotImplementedError('tensor structure; checked by brute.py instead')
    c = (a - ap)**2 / (a * ap)
    e = sp.expand(T / ((a * ap)**(Dp / 2 + 1) * H**4))
    e = e.subs(rr**2, (Y + c) / (a * ap * H**2))
    e = e.subs(rr, sp.sqrt((Y + c) / (a * ap * H**2)))
    e = sp.expand(sp.powsimp(sp.expand_power_base(sp.expand(e), force=True), force=True))
    w = sp.Symbol('w', positive=True)
    e = sp.expand(sp.simplify(e.subs(ap, a * w)))
    Pw = sp.Poly(sp.expand(e * w**2), w)
    cs = {k: Pw.coeff_monomial(w**(k + 2)) for k in range(-2, 3)}
    assert sp.simplify(cs[2] - cs[-2]) == 0 and sp.simplify(cs[1] - cs[-1]) == 0
    Ps = [sp.expand(cs[0] - 2 * cs[2]), sp.expand(cs[1]), sp.expand(cs[2])]
    out = []
    for v in Ps:
        for k in range(6, -1, -1):
            for nm in 'FAB':
                f = sp.Function(nm)
                v = v.subs(sp.diff(f(Y), Y, k) if k else f(Y), sp.Symbol('%s_%d' % (nm, k)))
        v = sp.expand(v.subs(Dp, Dsym))
        row = {}
        for term in sp.Add.make_args(v):
            cf, kk, mm, Xn, jj = 1, 0, 0, None, 0
            for fac in sp.Mul.make_args(term):
                b, ex = fac.as_base_exp()
                if b.is_Symbol and b.name.startswith('F_'):
                    kk = int(b.name[2:])
                elif b.is_Symbol and b.name[0] in 'AB' and b.name[1] == '_':
                    Xn, mm = b.name[0], int(b.name[2:])
                elif b == Y:
                    jj = int(ex)
                else:
                    cf *= fac
            key = (0, 0, jj, kk, mm, Xn)
            row[key] = row.get(key, 0) + cf
        out.append(rc.clean(row))
    return out


# ------------------------------------------------------------------ decompositions from P's
def canonical(P):
    """unique {zeta, eps1, gamma1} decomposition with zero integration constants:
       f_zeta = I^4[P2]/16,  f_eps1 = I^2[P1 - (L0 L1 + L1 L0) f_zeta]/4,
       f_gamma1 = P0 - L0 L0 f_zeta - L0 f_eps1."""
    P0, P1, P2 = P
    fz = rc.scale(rc.integ(P2, 4), sp.Rational(1, 16))
    tz = rc.triple('zeta', fz)
    fe = rc.scale(rc.integ(rc.add(P1, rc.scale(tz[1], -1)), 2), sp.Rational(1, 4))
    te = rc.triple('eps1', fe)
    fg = rc.add(P0, rc.scale(tz[0], -1), rc.scale(te[0], -1))
    return {'zeta': rc.canon(fz), 'eps1': rc.canon(fe), 'gamma1': rc.canon(fg)}


def minimal_correction(P, kept_rows, head):
    """keep kept_rows (dict op->row, with header coefficients head[op]); P is the triple of
       the WHOLE term divided by the common factor that the table header multiplies, i.e. the
       target is  sum_op head[op] * op[f_op] = P.  Recompute eps1 (absorbs P1) and gamma1 (P0)."""
    T = rc.total_triple(kept_rows, head)
    for i in range(3):
        T[i] = rc.add(P[i], rc.scale(T[i], -1))
    assert rc.canon(T[2]) == {}, 'P2 residual nonzero: the kept rows are not consistent with P2'
    he, hg = head['eps1'], head['gamma1']
    fe = rc.canon(rc.scale(rc.integ(T[1], 2), sp.Integer(1) / (4 * he)))
    te = rc.triple('eps1', fe)
    fg = rc.canon(rc.scale(rc.add(T[0], rc.scale(te[0], -he)), sp.Integer(1) / hg))
    return {'eps1': fe, 'gamma1': fg}


# compact forms of the minimal corrections (derived by hand from the canonical output; the
# equality with the computed corrections is asserted in assemble()).
SIMPLE_CORR = {
    ('2A', 'eps1'): [r(-32, 0, 3, 0, 1, 2, 'A')],                         # -32 I^3[F'A'']
    ('2A', 'gamma1'): [r(64 * (D - 1), 0, 2, 0, 1, 2, 'A')],              # +64(D-1) I^2[F'A'']
    ('B', 'eps1'): [r(-2 * (D - 2), 0, 2, 0, 1, 1, 'B'), r(4 * (D - 14), 0, 3, 0, 1, 2, 'B')],
    ('B', 'gamma1'): [r(-4 * (D**2 - 1), 1, 1, 0, 1, 2, 'B'), r(-8 * (D - 1) * (D - 14), 0, 2, 0, 1, 2, 'B')],
}


# ------------------------------------------------------------------ assemble
DEFAULT_INPUTS = {
    'C1': PI.C1,
    # prefactors (after kappa~^2) of the audited terms of (B.104)
    'pref': {'1A': PI.C1, '2A': -PI.C1, '7A': -PI.C1, 'B': PI.C1},
    # header coefficients assumed for the rows (as printed, except eps1 of (2A): -C1)
    'head': {'1A': PI.C1, '2A': -PI.C1, '7A': -PI.C1, 'B': PI.C1},
    # convention: -iM^2 = sign130 * kappa~^2 * sum op f.  +1 = what (B.129) and the rows imply.
    'sign130': 1,
    'printed_rows': PI.P,
}


def assemble(inputs=None):
    inp = dict(DEFAULT_INPUTS)
    inp.update(inputs or {})
    s, pref, head = inp['sign130'], inp['pref'], inp['head']
    out = {}
    base = base_rows()
    for k in ['1A', '7A', '2A']:
        fac = pref[k] / (s * head[k])
        out['rows_' + k] = {op: rc.scale(row, fac) for op, row in base[k].items()}
    # exact P's (unit prefactor) and the rows from them, in units of (s*head)
    P2A = exact_P('2A')
    PB = exact_P('B')
    out['P_2A'] = P2A
    out['P_B'] = PB
    for k, P in [('2A', P2A), ('B', PB)]:
        fac = pref[k] / (s * head[k])
        Pn = [rc.scale(x, fac) for x in P]
        out['canonical_' + k] = canonical(Pn)
        kept_ops = [op for (op, t) in inp['printed_rows'] if t == k and op not in ('eps1', 'gamma1')]
        kept = {op: rc.from_list(inp['printed_rows'][(op, k)]) for op in kept_ops}
        mc = minimal_correction(Pn, kept, {**{op: 1 for op in kept_ops}, 'eps1': 1, 'gamma1': 1})
        out['mincorr_' + k] = mc
        out['mincorr_delta_' + k] = {
            op: rc.canon(rc.add(mc[op], rc.scale(rc.from_list(inp['printed_rows'].get((op, k), [])), -1)))
            for op in ('eps1', 'gamma1')}
    if inp['sign130'] == 1 and pref == DEFAULT_INPUTS['pref'] and head == DEFAULT_INPUTS['head']:
        for (k, op), lst in SIMPLE_CORR.items():
            assert rc.equal(out['mincorr_delta_' + k][op], rc.from_list(lst)), (k, op)
        out['simple_corr'] = SIMPLE_CORR
    # (129) in the table convention: 1st term = s * kappa~^2 * C1 * [eps1 f(1A) + zeta f(1A)]
    out['eq129_bracket'] = {op: rc.scale(row, s * head['1A']) for op, row in out['rows_1A'].items()}
    out['sign130'] = s
    return out


# ------------------------------------------------------------------ sequential pass
def corrected_outputs(res=None):
    """Final corrected T20 results (sequential pass) for later tasks (T22, T25, T26).
    Convention: -iM~^2_3ptcross(normal) = +kappa*kappa~ * sum_op op[f_op],  f_op = sum_k h_k f_op(k),
    kappa*kappa~ = (D-2) kappa^2/(8(D-1))  (T18-1; printed (B.130): -kappa~^2).
    Headers h_k: +C1 (1A), -C1 (2A, every operator), -C1 (7A), +C1 (B).
    Rows (as row lists (coef,l,n,j,k,m,X) = coef y^l I^n[y^j F^(k) X^(m)]):
      1A, 7A : printed rows (confirmed);
      2A     : derived rows (eq. T20:2Arows); equivalently printed rows + SIMPLE_CORR;
      B      : printed rows + SIMPLE_CORR (eps1, gamma1 changed); canonical set as alternative."""
    res = res or assemble()
    out = {'convention': "-iM~^2_3ptcross(normal) = +kappa*kappa~ sum_op op[f_op]; "
                         "kappa*kappa~ = (D-2)kappa^2/(8(D-1))",
           'prefactor_over_kappa2': PI.PREFACTOR_CORRECTED,
           'sign130': +1,
           'headers': {'1A': PI.C1, '2A': -PI.C1, '7A': -PI.C1, 'B': PI.C1}}
    rows = {}
    for k in ('1A', '7A'):
        rows[k] = {op: list(PI.P[(op, k)]) for (op, t) in PI.P if t == k}
    rows['2A'] = {op: rc.to_list(r_) for op, r_ in res['rows_2A'].items()}
    rows['2A_printed_plus_corr'] = {op: list(PI.P[(op, '2A')]) for (op, t) in PI.P if t == '2A'}
    rows['B'] = {op: list(PI.P[(op, 'B')]) for (op, t) in PI.P if t == 'B'}
    for op in ('eps1', 'gamma1'):
        rows['2A_printed_plus_corr'][op] = rows['2A_printed_plus_corr'].get(op, []) + list(SIMPLE_CORR[('2A', op)])
        rows['B'][op] = rows['B'].get(op, []) + list(SIMPLE_CORR[('B', op)])
    rows['B_canonical'] = {op: rc.to_list(r_) for op, r_ in res['canonical_B'].items()}
    out['rows'] = rows
    out['corrections'] = SIMPLE_CORR
    return out


def compare(res=None):
    """literal comparison of derived and printed rows (1A), (7A) and (129)."""
    res = res or assemble()
    lines = []
    for k in ['1A', '7A']:
        for op, row in res['rows_' + k].items():
            pr = rc.from_list(PI.P[(op, k)])
            lines.append('f_%s(%s): derived = printed ? %s' % (op, k, rc.equal(row, pr)))
    for op, row in res['eq129_bracket'].items():
        pr = rc.from_list(PI.PRINTED_TARGETS['B129'][op])
        lines.append('(129) %s coefficient: derived(table conv.) = printed ? %s ;  = -printed ? %s'
                     % (op, rc.equal(row, pr), rc.equal(row, rc.scale(pr, -1))))
    return lines


if __name__ == '__main__':
    import time
    t0 = time.time()
    res = assemble()
    for k in ['1A', '7A', '2A']:
        print('--- derived rows f(%s) (header %s):' % (k, DEFAULT_INPUTS['head'][k]))
        for op, row in res['rows_' + k].items():
            print('   %-6s: %s' % (op, rc.pretty(row)))
    for k in ['2A', 'B']:
        print('--- exact (u,y) expansion of O_%s (unit prefactor):' % k)
        for i, P in enumerate(res['P_' + k]):
            print('   P%d = %s' % (i, rc.pretty(P)))
    for k in ['2A', 'B']:
        print('--- minimal correction of the printed %s set: eps1, gamma1 rows replaced by' % k)
        for op, row in res['mincorr_' + k].items():
            print('   %-6s: %s' % (op, rc.pretty(row)))
        print('    difference corrected - printed (normal form):')
        for op, row in res['mincorr_delta_' + k].items():
            print('   %-6s: %s' % (op, rc.pretty(row)))
        print('    the same difference in compact form (asserted equal):')
        for op in ('eps1', 'gamma1'):
            print('   %-6s: %s' % (op, rc.pretty(rc.from_list(SIMPLE_CORR[(k, op)]))))
    for k in ['B']:
        print('--- canonical {zeta, eps1, gamma1} decomposition of f(%s):' % k)
        for op, row in res['canonical_' + k].items():
            print('   %-6s: %s' % (op, rc.pretty(row)))
    print('--- literal comparisons')
    for l in compare(res):
        print('   ' + l)
    co = corrected_outputs(res)
    print('--- sequential pass: corrected_outputs()')
    print('   convention:', co['convention'])
    for k in ('1A', '7A', '2A', 'B'):
        print('   rows %s (header %s):' % (k, co['headers'][k]))
        for op, row in co['rows'][k].items():
            print('      %-6s: %s' % (op, rc.pretty(rc.canon(rc.from_list(row)))))
    print('runtime %.1f s' % (time.time() - t0))
