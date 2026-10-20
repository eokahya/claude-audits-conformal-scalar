"""derived.py -- T31 targets recomputed from an inputs dictionary: assemble(inputs).

Purpose
    Recompute every T31 target (Paper C v3, Appendix D Tables VIII-X, Appendix E (E1)-(E2), the
    weights implicit in the entries, and the caption/column normalization) from printed inputs,
    so that corrections of the inputs can be propagated mechanically.

Method (chapter T31, Sec. "Derivation")
    A row  c_f(x) * H^4 a^p a'^K (Box/H^2)^N  of Table I/II/III (coupling w kappa^2, w = kt^2/kappa^2,
    1, ktt^2/kappa^2) contributes, through (27), (54) and the headers of Tables IV-VII,
        r.h.s. = u0(0,k) (H^4/(4 pi)^2) * w * a^(p-2) Dop^N S_K[f]  (+ (4 pi)^(4-P) if the caption
                                                                     carries (4 pi)^P instead of ^4),
    with Dop = Box/H^2 at k = 0 = -(a^2 d_a^2 + 4 a d_a)  (Eq. (47), k -> 0, as (54) requires),
    (aa')^3 -> (p, K) = (3, 3);  (aa')^2 (a^2 + a'^2) -> (4, 2) + (2, 4).
    The entry of Tables VIII-X is the a ln a and a part of  w a^(p-2) Dop^N S_K[f]  (the coefficient
    of u0(0,k) H^4/(4 pi)^2).  ln(aa')/x (Table II row 4, N = 0) = La * (1/x) + (ln a') (1/x); the
    weight a'^K ln a' is not tabulated in Tables IV-VII and is supplied by inputs['key_lnap'].

Inputs (dictionary; default_inputs() returns the printed values from printed_inputs.py)
    'rows'    : {'I'|'II'|'III': [(n, label, E, N, {'lnx/x': alpha, '1/x': beta, 'Laa/x': gamma})]}
    'key'     : {(K, f): S_K[f] as a function of (a, La)}   (default: printed Tables IV-VII)
    'key_lnap': {K: S_K^{ln a'}[1/x]}                        (default: engine_T31, not printed)
    'weight'  : {'I'|'II'|'III': w(D)}                        (Appendix-A sentence)
    'D'       : value of D in the weights (default 4)
    'weight_in_entry': {'VIII': bool, 'IX': bool, 'X': bool}  (default all True = kappa^2 units)
    'caption_power': P, the power of (4 pi) in the caption (default 4)
    'e1_box_power' : number of Box/H^2 applied in (E1) (default 3 = the operator Box^3/H^2)

Output of assemble(): dict with
    'rows'   : {'VIII'|'IX'|'X': {n: {'expr': late-time expression (a^1 and a^0 terms),
                                       'lead': (coef of a ln a, coef of a), 'faster': terms growing
                                       faster than a (must be 0)}}}
    'totals' : {'VIII'|'IX'|'X': (coef of a ln a, coef of a)}
    'E1', 'E2': late-time values of (1/a^2)(aa')^3 (Box^3/H^2)[ln x/(3x)] and of
                (1/a^2)(aa')^2(a^2+a'^2)(Box^3/H^2)[-ln x/(6x)] in units of H^4 (normalization
                suppressed as in Appendix E)
    'caption_factor': (4 pi)^(4-P)  (= 1 iff the caption is consistent with the column unit)
    'sum'    : sum of the three Totals (in the normalization chosen by 'weight_in_entry')
    'closed_form' : the leading terms from the closed formula w 2^N a[-alpha L + (3 + N/2) alpha - beta]

Expected result (printed inputs): expected_output/derived.txt.  kappa^2-normalized totals
    VIII a[-ln a/40 + 9/80],  IX a[0 ln a + 11/2],  X a[0 ln a + 16]   (X raw: a[0 ln a + 192]).
Runtime: about 1 s.
"""
import sympy as sp
import printed_inputs as PI

a, La, Dsym = PI.a, PI.La, PI.D
RESULT = {'I': 'VIII', 'II': 'IX', 'III': 'X'}
PIECES = {'33': [(3, 3)], '22': [(4, 2), (2, 4)]}


def d_a(f):
    return sp.diff(f, a) + sp.diff(f, La)/a


def Dop(f):
    """Box/H^2 at k = 0 (Eq. (47) with k -> 0)"""
    return sp.expand(-(a**2*d_a(d_a(f)) + 4*a*d_a(f)))


def Dop_n(f, n):
    for _ in range(n):
        f = Dop(f)
    return f


def apower(t):
    c, ex = t.as_coeff_exponent(a)
    return ex


def late_parts(expr):
    """split into (a^1 part, a^0 part, faster-growing part)"""
    e1 = e0 = fast = 0
    for t in sp.Add.make_args(sp.expand(expr)):
        p = apower(t)
        if p > 1:
            fast += t
        elif p == 1:
            e1 += t
        elif p == 0:
            e0 += t
    # a^1 terms must be at most linear in La
    c1 = sp.expand(e1/a)
    if sp.Poly(c1, La).degree() > 1 if c1 != 0 else False:
        fast += sp.expand(a*(c1 - c1.coeff(La, 0) - La*c1.coeff(La, 1)))
        c1 = c1.coeff(La, 0) + La*c1.coeff(La, 1)
    return sp.expand(c1), sp.expand(e0), sp.expand(fast)


def default_key_lnap():
    import engine_T31 as E
    out = {}
    for K in (2, 3, 4):
        ex = E.asym(E.S(K, '1/x*lnap'), 6)
        out[K] = ex.subs(E.La, La).subs(E.a, a)
    return out


def default_inputs():
    return {
        'rows': {t: [tuple(r) for r in PI.ROWS[t]] for t in ('I', 'II', 'III')},
        'key': dict(PI.KEY),
        'key_lnap': default_key_lnap(),
        'weight': dict(PI.WEIGHT),
        'D': 4,
        'weight_in_entry': {'VIII': True, 'IX': True, 'X': True},
        'caption_power': 4,
        'e1_box_power': 3,
    }


def row_value(row, key, key_lnap, w):
    """w * sum_{(p,K)} a^(p-2) Dop^N [ sum_f c_f S_K[f] ]  (full expression from the given key)"""
    n, lab, E, N, coef = row
    tot = 0
    for (p, K) in PIECES[E]:
        g = 0
        for f, c in coef.items():
            if f in ('lnx/x', '1/x'):
                g += c*key[(K, f)]
            elif f == 'Laa/x':
                assert N == 0, "ln(aa') with derivatives: ordering ambiguous"
                g += c*(La*key[(K, '1/x')] + key_lnap[K])
            else:
                raise ValueError(f)
        tot += a**(p - 2)*Dop_n(sp.expand(g), N)
    return sp.expand(w*tot)


def closed_form(row, w):
    """leading terms for E='22' rows: w 2^N a [ -alpha La + (3 + N/2) alpha - beta ]"""
    n, lab, E, N, coef = row
    if E != '22':
        return (0, 0)
    al = coef.get('lnx/x', 0)
    be = coef.get('1/x', 0)
    return (sp.nsimplify(-w*2**N*al), sp.nsimplify(w*2**N*((3 + sp.Rational(N, 2))*al - be)))


def assemble(inputs=None):
    inp = default_inputs() if inputs is None else inputs
    Dval = inp.get('D', 4)
    cap = sp.Integer(4)**0*(4*sp.pi)**(4 - inp.get('caption_power', 4))
    out = {'rows': {}, 'totals': {}, 'closed_form': {}, 'caption_factor': sp.simplify(cap)}
    for t in ('I', 'II', 'III'):
        T = RESULT[t]
        w = sp.nsimplify(inp['weight'][t].subs(Dsym, Dval)) if inp['weight_in_entry'][T] else 1
        out['rows'][T] = {}
        out['closed_form'][T] = {}
        cL = c1 = 0
        for row in inp['rows'][t]:
            val = cap*row_value(row, inp['key'], inp['key_lnap'], w)
            lead, e0, fast = late_parts(val)
            pair = (sp.expand(lead.coeff(La, 1)), sp.expand(lead.coeff(La, 0)))
            out['rows'][T][row[0]] = {'expr': sp.expand(a*lead + e0), 'lead': pair, 'faster': fast,
                                      'a0': e0}
            cf = closed_form(row, w)
            out['closed_form'][T][row[0]] = (cap*cf[0], cap*cf[1])
            cL += pair[0]
            c1 += pair[1]
        out['totals'][T] = (sp.nsimplify(cL), sp.nsimplify(c1))
    out['sum'] = tuple(sp.nsimplify(sum(out['totals'][T][i] for T in ('VIII', 'IX', 'X'))) for i in (0, 1))
    # Appendix E
    rowsII = {r[0]: r for r in inp['rows']['II']}
    r1 = rowsII[1]
    nE1 = inp.get('e1_box_power', 3)
    e1row = (1, r1[1], r1[2], nE1, r1[4])
    out['E1'] = late_parts(row_value(e1row, inp['key'], inp['key_lnap'], 1))[1]
    out['E2'] = sp.expand(a*late_parts(row_value(rowsII[5], inp['key'], inp['key_lnap'], 1))[0])
    return out


def fmt(pair):
    cL, c1 = pair
    return f"a[({cL}) ln a + ({c1})]"


def derived_targets(key_source='printed'):
    """targets from the printed key integrals ('printed') or from the exact engine ('engine')."""
    inp = default_inputs()
    if key_source == 'engine':
        import engine_T31 as E
        key = {}
        for K in (1, 2, 3, 4):
            for f in ('1/x', 'lnx/x', 'lnx', 'ln2x'):
                key[(K, f)] = E.asym(E.S(K, f), 6).subs(E.La, La).subs(E.a, a)
        inp['key'] = key
    return assemble(inp)



# =================================================================================================
# SEQUENTIAL PASS: corrected inputs (corrected_inputs.py) -> corrected Tables VIII'-X'
# =================================================================================================
def assemble_corrected(tables=None, nu=None, n=0):
    """Late-time content of the corrected tables (rows without nabla^2) fed through
    entry = nu c a^(p-2) Dop^N S_K[f]  (exact engine, through O(a^-n)).
    Returns {(table, rep): {'rows': [(label, (coef a ln a, coef a), a^0 part)], 'total': expr}}."""
    import corrected_inputs as CI
    import check_corrected as C
    tables = CI.TABLES_CORR if tables is None else tables
    nu = {k: sp.nsimplify(v.subs(CI.D, 4)) for k, v in (CI.NU_CORR if nu is None else nu).items()}
    W2 = sp.expand(C.w2_pair_routeA().subs(sp.log(C.a), C.La))
    out = {}
    for t, reps in tables.items():
        for rep in reps:
            tot, lead_rows = C.evaluate(t, rep, nu[t], W2, verbose=False)
            out[(t, rep)] = {'rows': lead_rows, 'total_a0': tot,
                             'total_fall': C.falling(t, rep, nu[t], W2, 2) if n else None}
    return out


def corrected_outputs():
    """Final corrected T31 results for later tasks (sequential pass)."""
    import corrected_inputs as CI
    res = assemble_corrected(n=2)
    fmt = lambda p: '0' if p == (0, 0) else f"a[{p[0]} ln a + {p[1]}]"
    tab = {}
    for (t, rep), d in res.items():
        tab[f"{CI.RESULT_OF[t]}' from {t}' [{rep}]"] = {
            'rows (paper format, units u0(0,k) H^4/(4pi)^2, nu included)': {lab: fmt(ld) for lab, ld, a0 in d['rows']},
            'Total (a ln a, a)': fmt((sp.nsimplify(sum(ld[0] for lab, ld, a0 in d['rows'])),
                                      sp.nsimplify(sum(ld[1] for lab, ld, a0 in d['rows'])))),
            'Total through O(a^-2)': str(d['total_fall']),
        }
    return {
        'rule': 'entry = nu c a^(p-2) Dop^N S_K[f]; (aa\')^3 -> (3,3); (aa\')^2(a^2+a\'^2) -> (4,2)+(2,4); nabla^2 rows -> 0 '
                'under (54) (exact); Dop = Box/H^2|_(k=0) = -(a^2 d_a^2 + 4 a d_a); nu = -1/36 (I\', moot), 1 (II\'), 1/12 (III\')',
        'closed_formula_rows_5_8': 'nu 2^N a[-alpha ln a + (3 + N/2) alpha - beta]; Total lead = -nu T_lam a ln a + nu(3T_lam - T_om) a, '
                                   'T_lam, T_om = ln y/y and 1/y tails of the (aa\')^2(a^2+a\'^2) kernel (rows without nabla^2)',
        'tables': tab,
        'VIII_corrected': "0 identically (Table I' = 0, T08-1/T12); T12's null-combination rows give only the constant "
                          "161/60 (V5) or -277/180 (V5b): the S3 part h3 of Table I''s hidden local content",
        'pairing_checks': "kinetic: d3(L) 265/6 + rep-R constant -265/6 = 0 (shift symmetry); cross: R2 -917/72 + 797/72 = "
                          "R3 -5/3 + 0 = -5/3; Paper A: V5 -47/20 + 161/60 = V5b 337/180 - 277/180 = 1/3 (B/C sign, "
                          "units u0 H^4/(4pi)^2 = i kappa^2 H^4 a^2 delta^4/16pi^2)",
        'renormalized_constant_source': "(4pi)^2 Delta c3 + 2 (4-point) + h3 + c_kin + c_cross; with T28's pairing (V5, "
                                        "rep R, canonical): (4pi)^2 Delta c3 - 2369/60; arbitrary (Delta c3); no a ln a, a, "
                                        "ln^2 a, ln a term; falling terms -9/a^2 (kinetic), +2/a^2 (cross)",
        'E1_corrected': '(1/a^2)(aa\')^3 (Box^3/H^2)[ln x/(3x)] -> H^4[-(4/3) ln^2 a + (28/3) ln a - 14 + 8 pi^2/9] + O(ln a/a) -> 0',
        'E2': 'H^4 a[(4/3) ln a - 6] (confirmed; with corrected inputs Table II\' row 5 is unchanged, so (E2) stands)',
        'caption': '(4 pi)^4 required (Erratum item 4 correct; v3 already prints it); (Ext. opr) must be read as the '
                   'dimensionless c a^p a\'^K (Box/H^2)^N; column unit u0(0,k) H^4/(4 pi)^2 confirmed',
    }

if __name__ == '__main__':
    import sys
    if len(sys.argv) > 1 and sys.argv[1] == 'corrected':
        import json
        print(json.dumps(corrected_outputs(), indent=1))
        sys.exit(0)
    for src in ('printed', 'engine'):
        out = derived_targets(src)
        print(f"=== key integrals from: {src}  (entries in kappa^2 units: weights 1/144, 1, 1/12 included) ===")
        for T in ('VIII', 'IX', 'X'):
            print(f"Table {T}:")
            for n, d in out['rows'][T].items():
                extra = '' if d['faster'] == 0 else f"   FASTER GROWTH: {d['faster']}"
                a0 = f"   [a^0 part: {d['a0']}]" if (src == 'engine' or n <= 4) else ''
                print(f"   row {n}: {fmt(d['lead'])}{a0}{extra}")
            print(f"   Total : {fmt(out['totals'][T])}")
        print("(E1) late-time value (Box^3/H^2):", sp.expand(out['E1']))
        print("(E2) late-time value          :", out['E2'])
    print("=== sum VIII + IX + X of the kappa^2-normalized Totals, for the candidate cross weights ===")
    for wIII in (sp.Rational(1, 12), sp.Rational(1, 144)):
        inp = default_inputs()
        inp['weight'] = dict(inp['weight'])
        inp['weight']['III'] = wIII
        out = assemble(inp)
        print(f"   ktt^2/kappa^2 = {wIII}:  X Total {fmt(out['totals']['X'])},  sum {fmt(out['sum'])}")
    inp = default_inputs()
    inp['weight_in_entry'] = {'VIII': False, 'IX': False, 'X': False}
    out = assemble(inp)
    print("=== raw entries (no coupling ratio; units of each table's own coupling) ===")
    for T in ('VIII', 'IX', 'X'):
        print(f"Table {T}: " + "; ".join(f"{n}: {fmt(d['lead'])}" for n, d in out['rows'][T].items() if n >= 5)
              + f"; Total {fmt(out['totals'][T])}")
