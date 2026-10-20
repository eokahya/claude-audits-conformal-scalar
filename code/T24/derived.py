"""derived.py -- T24: the finite nonlocal kinetic 3-point terms of Paper B (arXiv:1704.05880v3) at D = 4:
Table VI and the finite part of (151), first from the PRINTED inputs (first draft) and then, in the
sequential pass, from OUR CORRECTED inputs (T15, T16, T17 and the dropped D = 4 logarithms found here).

Sections
  (1) localization: power rule of Box, (139)-(141) recovered, D = 4 nonlocal parts of (1/y)^(D-2),
      (1/y)^(D-1), (1/y)^D (add-zero construction), compared with the printed (145)-(147);
  (2) assemble(inputs): Table VI = s_N * sum_X [X f_X]_nonlocal(D = 4) + Table I, row by row;
  (3) inputs dictionaries: printed (first draft), working (printed Totals with the two values that the
      printed Table VI evidently used), corrected (sequential pass);
  (4) the canonical (representation-independent) content of the corrected Table VI and a second,
      canonical localized representation without nabla^2 rows;
  (5) the finite part of (151);
  (6) comparison printed vs corrected, with the split into errors inherited from the ledger and new errors;
  (7) verdicts and corrected_outputs().

Corrected inputs (corrected_inputs.py): T17 Totals (1/y)^(D-1), (1/y)^(D-2) coefficients and the D = 4 1/y slot
(c + l ln(y/4))/y; T15 Table I; s_N = +1 (T16-6); plus DROPPED_LOGS: the y^0 ln y terms of f_delta and f_zeta at
D = 4, which the Totals format drops (rows_D4.py; check_direct_D4.py shows that without them the assembled table
misses part of the kernel).

assemble(inputs) recomputes the rows from an inputs dictionary:
  'totals'    {X: {'c1': expr(D), 'c2': expr(D), 'e': number, optional 'c0': expr(D), optional 'finite': expr(y)}}
              f_X = Nfac(D)[c0 y^-D + c1 y^(1-D) + c2 y^(2-D)] + (H^4/pi^4)[e/y + finite(y)]
  'N0','N1','N2' {k: g_k(x)}: nonlocal part at D=4 of (1/y)^D, (1/y)^(D-1), (1/y)^(D-2) as sum_k (Box/H^2)^k g_k(x)
  'operators' {X: [(weight, prefactor class, nBox, nLap), ...]}        ((90)-(100))
  'tableI'    {row key: function of x and lnaa}
  's_N'       +1 or -1:  -iM^2_3ptK,normal = s_N kappa^2 sum_X X f_X
and returns {row key: coefficient of kappa^2 H^4/(4pi)^4}, row key = (prefactor class, nBox, nLap), H power
H^(4 - 2 nBox - 2 nLap).  Exact SymPy algebra.  Expected output: expected_output/derived.txt.  Runtime ~3 s.
"""
import sympy as sp
import printed_inputs as P
import corrected_inputs as CI

R = sp.Rational
D, x, lnaa = P.D, P.x, P.lnaa
lx = sp.log(x)
Y = sp.Symbol('y', positive=True)
eps = sp.Symbol('epsilon')
LAM, OMG = lx/x, 1/x          # lambda = ln x / x, omega = 1/x


# ---------------------------------------------------------------- (1) localization, nonlocal parts
def box_y(f, Dval):
    """Box/H^2 on a function of y away from coincidence: (4y - y^2) f'' + D (2 - y) f'."""
    return sp.expand((4*Y - Y**2)*sp.diff(f, Y, 2) + Dval*(2 - Y)*sp.diff(f, Y))


def power_rule():
    """Box(4/y)^p/H^2 = c_up (4/y)^(p+1) + c_same (4/y)^p, for symbolic p and D (away from x = x')."""
    p = sp.Symbol('p')
    f = (4/Y)**p
    g = sp.expand(sp.powsimp(sp.expand(box_y(f, D)/f)))
    c_up = sp.simplify(sp.expand(g).coeff(Y, -1)/4)
    c_same = sp.simplify(g - 4*c_up/Y)
    return p, sp.factor(c_up), sp.factor(c_same)


def derive_nonlocal_parts():
    """Return N4, N2, N1, N0 {power of Box/H^2: g(x)} for (4/y)^(D-2), (1/y)^(D-2), (1/y)^(D-1), (1/y)^D at D = 4.
    (141) minus 2/((D-4)(D-3)) x the zero (142), both brackets expanded in eps = D-4 at fixed y; then (140), (139)."""
    u = sp.Symbol('u', positive=True)            # u = 4/y = 1/x
    Dv = 4 + eps
    br1 = u**(Dv - 3) - u**(Dv/2 - 1)
    br2 = u**(Dv - 3) - Dv*(Dv - 2)/(8*(Dv - 3))*u**(Dv/2 - 1)
    t1 = sp.series(2/(eps*(Dv - 3))*br1, eps, 0, 1).removeO()
    t2 = sp.series(-4/eps*br2, eps, 0, 1).removeO()
    conv = lambda e: sp.expand(sp.expand_log(sp.expand(sp.expand_log(e, force=True)).subs(u, 1/x), force=True))
    N4 = {1: conv(t1), 0: conv(t2)}
    N2 = {k: sp.expand(v/16) for k, v in N4.items()}
    A140 = P.LOC_139_141['(140)']['A'].subs(D, 4)
    B140 = P.LOC_139_141['(140)']['B'].subs(D, 4)
    N1 = {}
    for k, v in N2.items():
        N1[k + 1] = N1.get(k + 1, 0) + R(1, 4)*A140*v
        N1[k] = N1.get(k, 0) + R(1, 4)*B140*v
    A139 = P.LOC_139_141['(139)']['A'].subs(D, 4)
    N0 = {k + 1: sp.expand(R(1, 4)*A139*v) for k, v in N1.items()}
    clean = lambda d: {k: sp.expand(v) for k, v in d.items() if sp.expand(v) != 0}
    return clean(N4), clean(N2), clean(N1), clean(N0)


def printed_nl_at4(d):
    return {k: sp.expand(v.subs(D, 4)) for k, v in d.items()}


# ---------------------------------------------------------------- (2) assembly
def contributions(inputs):
    """Per-operator contributions {X: {row key: g(x)}} in units kappa^2 H^4/(4pi)^4 (s_N included)."""
    s = inputs['s_N']
    out = {}
    for X, tot in inputs['totals'].items():
        at4 = lambda v: sp.nsimplify(sp.sympify(v).subs(D, 4))
        c0, c1, c2 = at4(tot.get('c0', 0)), at4(tot['c1']), at4(tot['c2'])
        e = sp.nsimplify(tot['e'])
        g = {}
        for c, N in ((c0, inputs.get('N0', {})), (c1, inputs['N1']), (c2, inputs['N2'])):
            if c != 0:
                if not N:
                    raise ValueError(f"{X}: nonzero coefficient but no nonlocal part supplied")
                for k, v in N.items():
                    g[k] = g.get(k, 0) + 256*c*v
        fin = sp.expand_log(sp.expand(256*sp.sympify(tot.get('finite', 0)).subs(Y, 4*x)), force=True)
        g[0] = sp.expand(g.get(0, 0) + 256*e*R(1, 4)/x + fin)
        rows = {}
        for (w, pref, nb, nl) in inputs['operators'][X]:
            for k, v in g.items():
                key = (pref, nb + k, nl)
                rows[key] = sp.expand(rows.get(key, 0) + s*w*v)
        out[X] = {k: v for k, v in rows.items() if v != 0}
    return out


def assemble(inputs):
    """Rows of Table VI: s_N * sum_X [X f_X]_nonlocal (D = 4) + Table I."""
    rows = {}
    for X, c in contributions(inputs).items():
        for k, v in c.items():
            rows[k] = sp.expand(rows.get(k, 0) + v)
    for k, v in inputs.get('tableI', {}).items():
        rows[k] = sp.expand(rows.get(k, 0) + v)
    return {k: v for k, v in rows.items() if v != 0}


# ---------------------------------------------------------------- (3) inputs dictionaries
def default_inputs(s_N=+1, tableI='printed', beta2_variant=False, use_derived_N=False):
    """First draft: inputs dictionary built from printed_inputs.py (or one of the variants)."""
    totals = {k: dict(v) for k, v in P.TOTALS.items()}
    if beta2_variant:
        totals['beta2']['c2'] = -totals['beta2']['c2']
    _, N2d, N1d, N0d = derive_nonlocal_parts()
    if use_derived_N:
        N2, N1 = N2d, N1d
    else:
        N2, N1 = printed_nl_at4(P.NL_145), printed_nl_at4(P.NL_146)
    if tableI == 'printed':
        TI = dict(P.TABLE_I)
    elif tableI == 'no12lnx':
        TI = dict(P.TABLE_I)
        TI[('aa2', 0, 1)] = sp.expand(TI[('aa2', 0, 1)] - 12*lx)
    elif tableI == 'none':
        TI = {}
    else:
        raise ValueError(tableI)
    ops = {k: v for k, v in P.OPERATORS.items() if k in totals}
    return dict(totals=totals, N0=N0d, N1=N1, N2=N2, operators=ops, tableI=TI, s_N=s_N)


def working_inputs():
    """Printed Totals and printed Table I, except for the two input values that the printed Table VI evidently
    used instead of the printed Totals (both are the Totals of the paper's own printed rows):
      c2(beta2) = (D-2)(D^2-4D-4)/512 (= -1/64; printed Total has the opposite sign; T17-1),
      c1(eps3)  = 0                   (the printed (1/y)^(D-1) term of Table XIX is spurious; T17-4).
    Rows that the printed Table VI does not reproduce from these inputs contain NEW (assembly) errors."""
    inp = default_inputs(s_N=+1)
    inp['totals']['beta2']['c2'] = (D - 2)*(D**2 - 4*D - 4)/512
    inp['totals']['eps3']['c1'] = sp.Integer(0)
    return inp


# y^0 ln y terms of the D = 4 coefficient functions that the Totals format drops (rows_D4.py, units H^4/pi^4);
# delta and zeta both contain Lap, which annihilates constants, so ln y may be written as ln(y/4) = ln x.
DROPPED_LOGS = {'delta': R(3, 128), 'zeta': R(-1, 32)}


def corrected_inputs_dict(dropped_logs=True, tableI='corrected'):
    """Sequential pass: corrected Totals (T17), D = 4 slot (c + l ln(y/4))/y, dropped y^0 logs, corrected Table I."""
    totals = CI.totals_for_assemble()
    if dropped_logs:
        for X, c in DROPPED_LOGS.items():
            totals[X]['finite'] = totals[X]['finite'] + c*sp.log(Y/4)
    _, N2d, N1d, N0d = derive_nonlocal_parts()
    TI = dict(CI.TABLE_I_CORR) if tableI == 'corrected' else (dict(P.TABLE_I) if tableI == 'printed' else {})
    return dict(totals=totals, N0=N0d, N1=N1d, N2=N2d, operators=dict(CI.OPERATORS), tableI=TI, s_N=CI.S_N_CORR)


# ---------------------------------------------------------------- (4) canonical content
# The corrected D = 4 kinetic kernel at x != x' (check_direct_D4.py: direct evaluation of the nine terms of (62);
# equal to the corrected table):  kernel/kappa^2 = H^8/(4pi)^4 (aa') [p^2 Phi_pp + p s Phi_ps + s^2 Phi_ss],
# p = aa', s = a^2 + a'^2.
PHI_CORR = {'pp': 3840/Y**4 - 384/Y**3, 'ps': -1920/Y**4, 'ss': sp.Integer(0)}
CLOSED_FORM = ("-iM~^2_kin|_{x != x', D=4} = -(kappa^2 H^8/(4 pi)^4) [ 384 (aa')^3/y^3 + 1920 (aa')^2 (a-a')^2/y^4 ]"
               " = -(kappa^2 H^2/(4 pi)^4) [ 384/Dx^6 + 1920 Deta^2/Dx^8 ],  Dx^2 = |x-x'|^2 - Deta^2")


def canonical_rep_rows():
    """A second localized representation of the same kernel: Phi_pp on (aa')^3 H^4, Phi_ps on (aa')^2(a^2+a'^2) H^4,
    localized with the pointwise identities y^-(4-k) = N_{D-k} (k = 0, 1, 2) at D = 4.  No nabla^2 rows."""
    _, N2, N1, N0 = derive_nonlocal_parts()
    Ns = {4: N0, 3: N1, 2: N2}
    rows = {}
    for pref, phi in (('aa3', PHI_CORR['pp']), ('aa2s', PHI_CORR['ps'])):
        pe = sp.Poly(sp.expand(phi*Y**4), Y)
        for (k,), c in pe.terms():
            n = 4 - k                       # power of 1/y
            for b, g in Ns[n].items():
                key = (pref, b, 0)
                rows[key] = sp.expand(rows.get(key, 0) + c*g)
    return {k: v for k, v in rows.items() if v != 0}


# ---------------------------------------------------------------- (5) finite part of (151)
def eq151_finite(inputs=None):
    """Finite nonlocal part of alpha acting on the Table XI Total (units H^4/(4pi)^4, no kappa^2)."""
    inputs = inputs or default_inputs(s_N=+1, tableI='none')
    return contributions(inputs)['alpha']


def fmt(e):
    return sp.collect(sp.expand(e), [lnaa, lx], evaluate=True)


ALL_KEYS = [('aa3', 3, 0), ('aa3', 2, 0), ('aa3', 1, 0), ('aa3', 0, 0),
            ('aa2s', 3, 0), ('aa2s', 2, 0), ('aa2s', 1, 0), ('aa2s', 0, 0),
            ('aa2', 0, 1), ('aa2', 1, 1), ('aa2', 2, 1),
            ('aa1s', 0, 1), ('aa1s', 1, 1), ('aa1s', 2, 1), ('aa1', 0, 2)]


def table_str(rows, title, keys=None):
    keys = keys or ALL_KEYS
    lines = [title]
    for k in keys + [k for k in rows if k not in keys]:
        lines.append(f"  {P.row_name(k):36s}: {fmt(rows.get(k, 0))}")
    return '\n'.join(lines)


# ---------------------------------------------------------------- (6) comparison and classification
def classify():
    """For every key: printed P, working-input assembly W, corrected assembly in the Totals format C0 (no dropped
    logarithms) and corrected C.  Components: new assembly error P - W, inherited W - C0 (ledger input corrections),
    new dropped-log part C0 - C.  Verdict 'confirmed' if P = C."""
    import printed_targets as T
    Wr = assemble(working_inputs())
    C0r = assemble(corrected_inputs_dict(dropped_logs=False))
    Cr = assemble(corrected_inputs_dict())
    out = []
    for k in ALL_KEYS:
        p = sp.expand(T.TABLE_VI_PRINTED.get(k, 0))
        w = sp.expand(Wr.get(k, 0))
        c0 = sp.expand(C0r.get(k, 0))
        c = sp.expand(Cr.get(k, 0))
        comp = dict(new=sp.expand(p - w), inherited=sp.expand(w - c0), droppedlog=sp.expand(c0 - c))
        if sp.expand(p - c) == 0:
            v = 'confirmed'
        else:
            v = ' + '.join(lab for n, lab in (('new', 'new'), ('inherited', 'inherited'), ('droppedlog', 'dropped log'))
                            if comp[n] != 0)
        out.append(dict(key=k, row=(T.ROW_ORDER.index(k) + 1) if k in T.ROW_ORDER else None, printed=p,
                        working=w, corrected=c, verdict=v, **comp))
    return out


# ---------------------------------------------------------------- (7) verdicts (sequential pass)
VERDICTS = {
    "(151) finite part": "confirmed as the localization of alpha on the printed Table XI Total; as alpha f_alpha it lacks "
                         "the 1/y slot of the corrected Total (inherited from T17-5): extra (aa')^3 Box^2 [-6 ln x/x - 12/x]",
    "Table VI row 1  (aa')^3 Box^3/H^2": "confirmed",
    "Table VI row 2  (aa')^3 Box^2": "new (alpha's term omitted) + inherited (T16-10, T17-2, T17-5)",
    "Table VI row 3  (aa')^3 H^2 Box": "inherited (T16-10, T17-2, T17-3, T17-5)",
    "Table VI row 4  (aa')^3 H^4": "inherited (T16-10, T17-2, T17-3, T17-5; Table I T15-4)",
    "Table VI row 5  (aa')^2(a^2+a'^2) Box^3/H^2": "confirmed",
    "Table VI rows 6, 7 (aa')^2(a^2+a'^2) Box^2, H^2 Box": "inherited (T17-1/T16-10, T17-3, T17-5); Table VI used the "
                                                       "rows' value c2(beta2) = -1/64, not the misprinted Total",
    "Table VI row 8  (aa')^2(a^2+a'^2) H^4": "new (sign of the 1/x term) + inherited (T16-10, T17-3, T17-5)",
    "Table VI rows 9, 10, 12, 13, 14 (nabla^2)": "new (several slips; not reproducible by any Totals) + inherited",
    "Table VI row 11 operator": "typo: (aa')^2 Lap Box^2/H^2, printed (aa')^2 H^2 Lap Box^2",
    "Table VI row 11 coefficient": "confirmed (ln x/(3x) = corrected value; the first-draft discrepancy came from the "
                                   "spurious (1/y)^(D-1) term of the Table XIX Total, T17-4)",
    "missing row (aa')(a^2+a'^2) Lap Box^2/H^2": "new (row omitted; corrected value -ln x/(6x))",
    "dropped y^0 logarithms of f_delta, f_zeta": "new: Table VI misses delta[(3/128) ln y] + zeta[-(1/32) ln y] (H^4/pi^4); "
                                                 "rows 13, 14 gain +6 ln x and -8 ln x",
    "12 ln x of Table I": "omitted from row 9 (assembly slip); moot, the corrected Table I has no such term (T15-4)",
    "relative sign normal part / Table I": "confirmed: Table VI uses +kappa^2 sum X f_X, the sign of the tables (T16-6)",
}


def corrected_outputs():
    """Final corrected T24 results for later tasks."""
    rows = assemble(corrected_inputs_dict())
    return {
        'tableVI_corrected_repR': {P.row_name(k): rows[k] for k in ALL_KEYS if k in rows},
        'tableVI_canonical_rep': {P.row_name(k): v for k, v in canonical_rep_rows().items()},
        'canonical_form_units_kappa2H8_over_(4pi)^4_times_aa': {k: v for k, v in PHI_CORR.items()},
        'closed_form': CLOSED_FORM,
        'dropped_logs_H4_over_pi4': {k: f"{v} ln y" for k, v in DROPPED_LOGS.items()},
        'eq151_alpha_finite_corrected': {P.row_name(k): v for k, v in
                                         eq151_finite(dict(corrected_inputs_dict(tableI='none'),
                                                           totals={'alpha': corrected_inputs_dict()['totals']['alpha']},
                                                           operators={'alpha': P.OPERATORS['alpha']})).items()},
    }


if __name__ == '__main__':
    import printed_targets as T
    print("== (1) localization: power rule and nonlocal parts at D = 4 ==")
    p, cu, cs = power_rule()
    print(f"  Box (4/y)^p / H^2 = [{cu}] (4/y)^(p+1) + [{cs}] (4/y)^p   (away from coincidence)")
    for pv, nm in ((D, '(139)'), (D - 1, '(140)'), (D - 2, '(141)')):
        cu_, cs_ = cu.subs(p, pv - 1), cs.subs(p, pv - 1)
        A, Bc = sp.simplify(1/cu_), sp.simplify(-cs_/cu_)
        pr = P.LOC_139_141[nm]
        print(f"  {nm}: derived A = {sp.factor(A)}, B = {sp.factor(Bc)};  printed A = {sp.factor(pr['A'])},"
              f" B = {sp.factor(pr['B'])};  agree: {sp.simplify(A - pr['A']) == 0 and sp.simplify(Bc - pr['B']) == 0}")
    N4, N2, N1, N0 = derive_nonlocal_parts()
    for nm, der, pr in (('(145) (1/y)^(D-2)', N2, P.NL_145), ('(146) (1/y)^(D-1)', N1, P.NL_146),
                        ('(147) (1/y)^D', N0, P.NL_147)):
        prd = printed_nl_at4(pr)
        keys = sorted(set(der) | set(prd), reverse=True)
        diff = {k: sp.factor(sp.simplify(der.get(k, 0) - prd.get(k, 0))) for k in keys}
        ok = all(v == 0 for v in diff.values())
        print(f"  {nm}: derived {der}")
        print(f"      printed at D=4 {prd};  derived - printed: {'0' if ok else diff}")

    print("\n== (2) FIRST DRAFT (printed inputs): derived Table VI, s_N = +1, printed Table I ==")
    main0 = assemble(default_inputs(s_N=+1))
    print(table_str(main0, "  rows:"))
    print("\n== (5) finite part of (151) (printed Table XI Total) ==")
    for k, v in eq151_finite().items():
        d = sp.simplify(v - T.EQ151_FINITE.get(k, 0))
        print(f"  {P.row_name(k):36s}: derived {fmt(v)};  printed {sp.expand(T.EQ151_FINITE.get(k, 0))};  diff {d}")

    print("\n== (3) SEQUENTIAL PASS: corrected inputs ==")
    print("  Totals: T17 corrected (c1, c2 at D=4; slot c, l); dropped y^0 logs (H^4/pi^4):", DROPPED_LOGS)
    C = contributions(corrected_inputs_dict())
    print("  contributions operator by operator (units kappa^2 H^4/(4pi)^4):")
    for X, rows in C.items():
        print(f"    {X}:")
        for k in ALL_KEYS:
            if k in rows:
                print(f"        {P.row_name(k):36s}: {fmt(rows[k])}")
    corr = assemble(corrected_inputs_dict())
    print("\n" + table_str(corr, "== corrected Table VI (representation R: paper's rows, T16/T17 Totals) =="))
    nodl = assemble(corrected_inputs_dict(dropped_logs=False))
    print("\n  difference made by the dropped y^0 logarithms (corrected minus Totals-format only):")
    for k in ALL_KEYS:
        d = sp.expand(corr.get(k, 0) - nodl.get(k, 0))
        if d != 0:
            print(f"    {P.row_name(k):36s}: {fmt(d)}")

    print("\n== (4) canonical content ==")
    print("  " + CLOSED_FORM)
    print("  Phi_pp =", PHI_CORR['pp'], "; Phi_ps =", PHI_CORR['ps'], "; Phi_ss =", PHI_CORR['ss'])
    print(table_str(canonical_rep_rows(), "  canonical localized representation (no nabla^2 rows):"))

    print("\n== (5') alpha f_alpha with the corrected Table XI Total (units H^4/(4pi)^4) ==")
    for k, v in corrected_outputs()['eq151_alpha_finite_corrected'].items():
        print(f"  {k:36s}: {fmt(v)}")

    print("\n== (6) printed vs working-input assembly vs corrected, and classification ==")
    print("  working inputs: printed Totals with c2(beta2) = -1/64 (rows' value, T17-1) and c1(eps3) = 0 (T17-4)")
    for r in classify():
        tag = 'row %2d' % r['row'] if r['row'] else 'absent'
        print(f"  {tag} {P.row_name(r['key']):34s} [{r['verdict']}]")
        print(f"      printed   : {fmt(r['printed'])}")
        print(f"      working   : {fmt(r['working'])}")
        print(f"      corrected : {fmt(r['corrected'])}")
        if r['new'] != 0:
            print(f"      new assembly error (printed - working)      : {fmt(r['new'])}")
        if r['inherited'] != 0:
            print(f"      inherited (working - corrected, Totals fmt) : {fmt(r['inherited'])}")
        if r['droppedlog'] != 0:
            print(f"      new, dropped y^0 logarithms                 : {fmt(r['droppedlog'])}")

    print("\n== first-draft variants (printed inputs), keys agreeing with the printed table ==")
    for name, inp in [("V0 printed inputs", default_inputs(s_N=+1)),
                      ("V2 c2(beta2) sign flipped", default_inputs(s_N=+1, beta2_variant=True)),
                      ("V4 s_N = -1", default_inputs(s_N=-1)),
                      ("W  working inputs", working_inputs()),
                      ("C  corrected inputs", corrected_inputs_dict())]:
        rows = assemble(inp)
        n = sum(sp.expand(rows.get(k, 0) - T.TABLE_VI_PRINTED.get(k, 0)) == 0 for k in ALL_KEYS)
        print(f"  {name:28s}: {n} of {len(ALL_KEYS)}")

    print("\n== (7) verdicts ==")
    for k, v in VERDICTS.items():
        print(f"  {k:52s}: {v}")
    print("\n== corrected_outputs() ==")
    for k, v in corrected_outputs().items():
        print(f"  {k}: {v}")
