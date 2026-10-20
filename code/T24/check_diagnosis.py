"""check_diagnosis.py -- T24: diagnosis of the differences between the derived and the printed Table VI of
Paper B (arXiv:1704.05880v3).  Pure bookkeeping on top of derived.py; no new physics input.

Question asked: can the printed rows be produced by the paper's own localization scheme (the printed
nonlocal parts of (145), (146) at D = 4, the operators (90)-(100), Table I) with SOME values of the D = 4
Total coefficients (c1, c2, e) of Tables XI-XX?  The rows are linear in these 30 numbers, so this is a
linear system.  Unknowns are fitted block by block (prefactor classes coupled by gamma3 and eps3):
  block 1: rows with (aa')^3 and (aa')^2(a^2+a'^2)  <- alpha, beta2, gamma1, gamma2, gamma3
  block 2: rows with (aa')^2, (aa')(a^2+a'^2), (aa') <- delta, eps1, eps2, eps3, zeta
The printed Table I (with or without its 12 ln x) is subtracted first.  For an inconsistent block, every
subset obtained by dropping one or two printed rows is tried, to locate the rows that cannot be fitted.
Also printed: (i) the operator decomposition of each derived row (which X contributes what);
(ii) the specific single changes that reproduce printed rows 2, 6, 7, 8.
Expected: block 1 is inconsistent as printed; it becomes consistent when row 2 is replaced by its value
without the alpha term and row 8's 1/x coefficient is flipped; the required Totals then differ from the
printed ones only in c2(beta2) (-1/64 instead of +1/64).  Block 2 is inconsistent in several ways (see
output).  Runtime: about 10 s.
Status (sequential pass): first-draft analysis on the PRINTED inputs; still valid.  It shows that the printed
rows 1-3 and the nabla^2 block cannot be produced by ANY choice of Totals, so their deviations contain new
assembly errors irrespective of the input corrections (classification in derived.classify()).
"""
import itertools
import sympy as sp
import printed_inputs as P
import printed_targets as T
import derived as Dv

R = sp.Rational
x, lnaa = P.x, P.lnaa
lx = sp.log(x)
OPS = ['alpha', 'beta2', 'gamma1', 'gamma2', 'gamma3', 'delta', 'eps1', 'eps2', 'eps3', 'zeta']
U = {X: sp.symbols(f'c1_{X} c2_{X} e_{X}') for X in OPS}
BLOCK = {1: (['alpha', 'beta2', 'gamma1', 'gamma2', 'gamma3'], ['aa3', 'aa2s']),
         2: (['delta', 'eps1', 'eps2', 'eps3', 'zeta'], ['aa2', 'aa1s', 'aa1'])}


def symbolic_rows(ops):
    tot = {X: dict(c1=U[X][0], c2=U[X][1], e=U[X][2]) for X in ops}
    inp = Dv.default_inputs(s_N=+1, tableI='none')
    inp['totals'] = tot
    inp['operators'] = {X: P.OPERATORS[X] for X in ops}
    return Dv.assemble(inp)


def coeff_eqs(expr):
    """Coefficients of ln(x)/x, 1/x, ln(x), 1 (as a list of expressions that must vanish)."""
    e = sp.expand(expr*x)
    Ls = sp.Symbol('Ls')
    e = sp.expand(e.subs(lx, Ls))
    poly = sp.Poly(e, Ls, x)
    return [c for c in poly.coeffs()]


def target_rows(tableI, row_override=None):
    tgt = {}
    for k, v in T.TABLE_VI_PRINTED.items():
        tgt[k] = sp.expand(v - tableI.get(k, 0))
    if row_override:
        tgt.update(row_override)
    return tgt


def solve_block(b, tgt, drop=()):
    ops, prefs = BLOCK[b]
    rows = symbolic_rows(ops)
    keys = sorted(set(k for k in rows if k[0] in prefs) | set(k for k in tgt if k[0] in prefs))
    eqs = []
    for k in keys:
        if k in drop:
            continue
        eqs += coeff_eqs(rows.get(k, 0) - tgt.get(k, 0))
    unknowns = [u for X in ops for u in U[X]]
    sol = sp.linsolve(eqs, unknowns)
    return sol, unknowns


def printed_D4():
    return {X: (sp.nsimplify(P.TOTALS[X]['c1'].subs(P.D, 4)) if hasattr(P.TOTALS[X]['c1'], 'subs') else P.TOTALS[X]['c1'],
                sp.nsimplify(P.TOTALS[X]['c2'].subs(P.D, 4)) if hasattr(P.TOTALS[X]['c2'], 'subs') else P.TOTALS[X]['c2'],
                P.TOTALS[X]['e']) for X in OPS}


def report(b, tgt, label):
    sol, unk = solve_block(b, tgt)
    ops, prefs = BLOCK[b]
    pr = printed_D4()
    if sol == sp.EmptySet:
        print(f"  block {b} [{label}]: INCONSISTENT (no Totals reproduce these printed rows)")
        keys = [k for k in T.ROW_ORDER if k[0] in prefs]
        for n in (1, 2):
            ok = []
            for drop in itertools.combinations(keys, n):
                s, _ = solve_block(b, tgt, drop)
                if s != sp.EmptySet:
                    ok.append(drop)
            if ok:
                print(f"      consistent after dropping {n} row(s): " +
                      '; '.join('[' + ', '.join('row %d' % (T.ROW_ORDER.index(k) + 1) for k in d) + ']' for d in ok))
                break
            else:
                print(f"      no subset with {n} row(s) dropped is consistent")
        return
    (s,) = list(sol)
    print(f"  block {b} [{label}]: consistent; required D=4 Totals (free parameters left symbolic):")
    for X in ops:
        vals = [s[unk.index(u)] for u in U[X]]
        same = [sp.simplify(v - p) == 0 for v, p in zip(vals, pr[X])]
        print(f"      {X:7s}: c1 = {vals[0]}, c2 = {vals[1]}, e = {vals[2]}   "
              f"(printed: {pr[X][0]}, {pr[X][1]}, {pr[X][2]}; equal: {same})")
    # gamma3 = 2 gamma1 + gamma2 and eps3 = 2 eps1 + eps2: only these combinations are determined
    combos = {1: [('gamma1 + 2 gamma3', 'gamma1', 'gamma3', 2), ('gamma2 + gamma3', 'gamma2', 'gamma3', 1)],
              2: [('eps1 + 2 eps3', 'eps1', 'eps3', 2), ('eps2 + eps3', 'eps2', 'eps3', 1)]}[b]
    sub = {}
    for nm, X1, X3, w in combos:
        for i, cn in enumerate(('c1', 'c2', 'e')):
            v = sp.simplify(s[unk.index(U[X1][i])] + w*s[unk.index(U[X3][i])])
            p = pr[X1][i] + w*pr[X3][i]
            print(f"      combination {nm:18s} {cn}: required {v};  printed {p}")
    if b == 1:
        # beta2's c2 with the printed gamma2 + gamma3 combination inserted
        F2c2 = pr['gamma2'][1] + pr['gamma3'][1]
        v = s[unk.index(U['beta2'][1])]
        v = sp.simplify(v.subs({U['gamma2'][1]: F2c2, U['gamma3'][1]: 0}))
        print(f"      beta2 c2 required, given the printed gamma2 + gamma3 combination: {v}  (printed {pr['beta2'][1]})")


if __name__ == '__main__':
    print("== (i) operator decomposition of the derived rows (s_N = +1) ==")
    C = Dv.contributions(Dv.default_inputs(s_N=+1))
    for k in Dv.ALL_KEYS:
        parts = [f"{X}: {sp.expand(C[X][k])}" for X in OPS if k in C[X]]
        print(f"  {P.row_name(k):34s} <- " + ' | '.join(parts))

    TI = P.TABLE_I
    TI12 = Dv.default_inputs(tableI='no12lnx')['tableI']
    print("\n== (ii) linear consistency of the printed rows with the paper's localization scheme ==")
    for b in (1, 2):
        report(b, target_rows(TI), 'printed rows, Table I printed')
        report(b, target_rows(TI12), 'printed rows, Table I without 12 ln x')
    # block 1 with the two suspected slips repaired
    fix = {('aa3', 2, 0): sp.expand(T.TABLE_VI_PRINTED[('aa3', 2, 0)] + (-2*lx/(3*x) + 1/(3*x))),
           ('aa2s', 0, 0): -4*lx/x + R(7, 2)/x}
    report(1, target_rows(TI, fix), 'row 2 + alpha term, row 8 with +7/(2x)')

    print("\n== (iii) single changes that reproduce printed rows ==")
    rows0 = Dv.assemble(Dv.default_inputs(s_N=+1))
    rowsb = Dv.assemble(Dv.default_inputs(s_N=+1, beta2_variant=True))
    a2 = C['alpha'][('aa3', 2, 0)]
    print(f"  row 2: derived - alpha's (aa')^3 Box^2 term = {sp.expand(rows0[('aa3', 2, 0)] - a2)};"
          f"  printed = {T.TABLE_VI_PRINTED[('aa3', 2, 0)]}")
    for k in (('aa2s', 2, 0), ('aa2s', 1, 0)):
        print(f"  row {T.ROW_ORDER.index(k) + 1}: with c2(beta2) = -1/64: {rowsb[k]};  printed = {T.TABLE_VI_PRINTED[k]}")
    k = ('aa2s', 0, 0)
    print(f"  row 8: derived {rows0[k]}; printed {T.TABLE_VI_PRINTED[k]}: they differ only in the sign of the 1/x term;")
    print("         beta2 does not enter this row, and the 1/x term of this row cannot be changed alone by")
    print("         c1 or c2 (their L and 1/x parts are tied: dX = -dL/2); a pure 1/x change needs e(gamma2)+e(gamma3)")
    eg = sp.Symbol('e_sum')
    print(f"         e(gamma2)+e(gamma3) required for -7/(2x): {sp.solve(sp.Eq(64*eg - 64*R(6, 256), -7), eg)[0]} (printed sum 3/128)")
