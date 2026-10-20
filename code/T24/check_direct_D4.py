"""check_direct_D4.py -- T24 (sequential pass): the decisive, representation-independent D = 4 test of Table VI
of Paper B (arXiv:1704.05880v3).

Idea.  At x != x' every delta term vanishes and the localization identities are exact at D = 4, so the rows of
Table VI must add up, POINTWISE, to the full kinetic kernel  -iM~^2_kin(x;x')/kappa^2  at D = 4 (the kinetic
4-point part is purely local).  That kernel is computed here DIRECTLY from the nine terms of B (62) (normal part
with the D = 4 propagators A, B, C; logarithm part k ln(aa')), without Tables XI-XX, without (138)-(147), and
without the rows of T16 or the Totals of T17.  All objects are reduced to the unique canonical form
      kernel/kappa^2 = H^8/(4pi)^4 (aa') [ p^2 Phi_pp(y) + p s Phi_ps(y) + s^2 Phi_ss(y) ],  p = aa', s = a^2 + a'^2,
and compared as exact functions of y (all points at once).  Calculus: canon.py (H = 1, units N^2 = table units).

Checks
  (0) canon.py sanity: Box f(y) = (4y - y^2) f'' + 4 (2 - y) f';  Lap f(y) = p P f + s Q f.
  (1) direct kernel of (62): normal and log parts; the constant cA of A drops out; ln(aa') cancels.
  (2) Table I: corrected (T15) = direct log part exactly; printed Table I differs.
  (3) complete D = 4 coefficient functions (rows_D4.py, T16 rows): sum_X X[f_X] = direct normal part exactly;
      the Totals format (y^-3, y^-2, y^-1, ln y/y) misses the image of the y^0 terms (only delta: 6 ln y and
      zeta: -8 ln y matter; the constants of eps2, eps3 are annihilated by Lap).
  (4) corrected Table VI (derived.assemble, representation R) = direct kernel exactly; without the dropped logs it
      is not; the canonical localized representation (no nabla^2 rows) = direct kernel exactly.
  (5) printed Table VI: canonical form minus direct kernel (nonzero), and the split of the difference into the
      new assembly errors, the inherited errors and the dropped logarithms (each nonzero, sum = total).
  (6) representation freedom: eps1[g] = gamma1[P g] + gamma2[Q g] pointwise, so nabla^2 rows can be traded for
      non-nabla^2 rows; dropping the nabla^2 rows (as Paper C does) is not well defined.
  (7) flat-space limit: with all four propagators replaced by the flat one (H -> 0 at fixed physical separation)
      the nine-term combination of (62) vanishes identically at x != x' (explicit62.py), so every correct table
      must sum to a kernel that is O(H^2) in conformal coordinates.  Expansion of the canonical forms in H at fixed
      (aa', Deta, Dx): the corrected kernel is exactly -(kappa^2 H^2/(4pi)^4)[384/Dx^6 + 1920 Deta^2/Dx^8]; the printed
      Table VI has nonzero H^0 (flat-space) terms.
Expected: every 'equal' line True; printed-table differences nonzero.  Runtime: about 20 s.
"""
import sympy as sp
import canon as C
import rows_D4 as RD
import printed_inputs as P
import printed_targets as T
import corrected_inputs as CI
import derived as Dv

x, lnaa = P.x, P.lnaa
Yc = C.Y


def canon_rows(rows):
    return C.canonical(C.rows_expr(rows, x, lnaa))


def canon_ops(fdict):
    """canonical form of sum_X X[f_X] for {X: f(Y)} with Y the canon.py symbol (units N^2)."""
    tot = 0
    for X, fx in fdict.items():
        for (w, pref, nb, nl) in P.OPERATORS[X]:
            g = fx
            for _ in range(nl):
                g = C.tidy(C.lap(g))
            for _ in range(nb):
                g = C.tidy(C.box(g))
            tot += w*C.PREF[pref]*g
    return C.canonical(tot)


def eq(c1, c2):
    return C.is_zero_canon(C.canon_diff(c1, c2))


def show(c, ind='      '):
    return ind + C.canon_str(c).replace('\n', '\n' + ind)


def main():
    print("== (0) calculus sanity ==")
    print("  Box f(y) = Bop f :", C.box_matches_Bop(), "   Lap f(y) = p P f + s Q f :", C.lap_matches_PQ())

    print("\n== (1) direct kernel of B (62) at D = 4, x != x' (units kappa^2 H^8/(4pi)^4 (aa')) ==")
    nor_c, log_c = C.direct_kernel(with_cA=True)
    cn_c = C.canonical(nor_c)
    print("  normal part with A = 4/y - 2 ln(y/4) - 1 + cA:")
    print(show(cn_c))
    print("  cA drops out:", all(sp.diff(cn_c[k], C.cA) == 0 for k in ('pp', 'ps', 'ss')),
          "  antisymmetric part:", cn_c['anti'])
    cl = C.canonical(log_c)
    print("  logarithm part (k ln(aa') in terms 1-4):")
    print(show(cl))
    print("  ln(aa') cancels (no Lu, Lv left):",
          all(not cl[k].has(C.Lu) and not cl[k].has(C.Lv) for k in ('pp', 'ps', 'ss')), "  antisym:", cl['anti'])
    cn = C.canonical(C.direct_kernel()[0])
    direct = {k: sp.expand(cn[k] + cl[k]) for k in ('pp', 'ps', 'ss')}
    print("  TOTAL direct kernel:")
    print(show(direct))
    phi = {k: sp.expand(Dv.PHI_CORR[k].subs(Dv.Y, Yc)) for k in ('pp', 'ps', 'ss')}
    print("  equal to derived.PHI_CORR (closed form):", eq(direct, phi))
    print("  closed form:", Dv.CLOSED_FORM)

    print("\n== (2) Table I versus the direct logarithm part ==")
    cTIc = canon_rows(CI.TABLE_I_CORR)
    print("  corrected Table I (T15) equal to direct log part:", eq(cTIc, cl))
    cTIp = canon_rows(P.TABLE_I)
    print("  printed Table I minus direct log part:")
    print(show(C.canon_diff(cTIp, cl)))

    print("\n== (3) complete D = 4 coefficient functions (T16 rows) versus the direct normal part ==")
    f = {k: v.subs(RD.y, Yc) for k, v in RD.f_full(with_cA=True).items()}
    cf = canon_ops(f)
    print("  sum_X X[f_X complete] equal to direct normal part (cA arbitrary):", eq(cf, cn))
    trunc, rem = {}, {}
    for op in RD.OPS:
        t_, r_, co = RD.split(f[op].subs(Yc, RD.y))
        trunc[op], rem[op] = t_.subs(RD.y, Yc), r_.subs(RD.y, Yc)
    print("  terms outside the Totals format (units N^2):", {k: v for k, v in rem.items() if v != 0})
    crem = canon_ops({k: v for k, v in rem.items() if v != 0})
    print("  their image (missing from any table built from the Totals format):")
    print(show(crem))
    crem2 = canon_ops({'delta': 6*sp.log(Yc), 'zeta': -8*sp.log(Yc)})
    print("  image equal to that of delta[6 ln y] + zeta[-8 ln y] alone:", eq(crem, crem2))
    ctr = canon_ops(trunc)
    print("  Totals format + image of the remainder = direct normal part:",
          eq({k: ctr[k] + crem[k] for k in ('pp', 'ps', 'ss')}, cn))
    # Totals format = T17 corrected Totals at D = 4
    t17 = {X: 256*(sp.nsimplify(t['c1'].subs(P.D, 4))/Yc**3 + sp.nsimplify(t['c2'].subs(P.D, 4))/Yc**2
                   + (t['c'] + t['l']*sp.log(Yc/4))/Yc) for X, t in CI.TOTALS_CORR.items()}
    print("  Totals-format parts equal to the T17 corrected Totals (cA = 0):",
          all(sp.simplify(sp.expand_log(trunc[X].subs(C.cA, 0) - t17[X], force=True)) == 0 for X in t17))

    print("\n== (4) corrected Table VI versus the direct kernel ==")
    rowsR = Dv.assemble(Dv.corrected_inputs_dict())
    cR = canon_rows(rowsR)
    print("  corrected Table VI (representation R) equal to direct kernel:", eq(cR, direct))
    rowsR0 = Dv.assemble(Dv.corrected_inputs_dict(dropped_logs=False))
    cR0 = canon_rows(rowsR0)
    print("  same without the dropped y^0 logarithms equal to direct kernel:", eq(cR0, direct))
    print("    missing part (direct - table):")
    print(show(C.canon_diff(direct, cR0)))
    cK = canon_rows(Dv.canonical_rep_rows())
    print("  canonical localized representation (no nabla^2 rows) equal to direct kernel:", eq(cK, direct))

    print("\n== (5) printed Table VI versus the direct kernel ==")
    cP = canon_rows(T.TABLE_VI_PRINTED)
    dP = C.canon_diff(cP, direct)
    print("  printed Table VI minus direct kernel (Lu, Lv = ln a, ln a'):")
    print(show(dP))
    cls = Dv.classify()
    parts = {}
    for comp in ('new', 'inherited', 'droppedlog'):
        rows = {r['key']: r[comp] for r in cls if r[comp] != 0}
        parts[comp] = canon_rows(rows) if rows else {'pp': 0, 'ps': 0, 'ss': 0}
        print(f"  canonical image of the '{comp}' component:")
        print(show(parts[comp]))
    tot = {k: sp.expand(sum(parts[c][k] for c in parts)) for k in ('pp', 'ps', 'ss')}
    print("  sum of the three components equal to (printed - direct):", eq(tot, dP))
    # the new assembly errors of the printed table, one by one (pointwise significance)
    print("  each new assembly error is a nonzero kernel (canonical image nonzero):")
    for r in cls:
        if r['new'] != 0:
            c = canon_rows({r['key']: r['new']})
            tag = 'row %2d' % r['row'] if r['row'] else 'absent'
            print(f"    {tag} {P.row_name(r['key']):34s}: nonzero = {not C.is_zero_canon(c)}")

    print("\n== (6) representation freedom ==")
    g = sp.Function('g')(Yc)
    Pg = 4*(Yc - 2)*sp.diff(g, Yc, 2) + 2*3*sp.diff(g, Yc)
    Qg = 4*sp.diff(g, Yc, 2)
    lhs = C.PREF['aa2']*C.lap(g)
    rhs = C.PREF['aa3']*Pg + C.PREF['aa2s']*Qg
    print("  eps1[g] = gamma1[P g] + gamma2[Q g]  (any g, D = 4):", sp.simplify(lhs - rhs) == 0)
    # the nabla^2 rows of the corrected table, converted, change the (aa')^2(a^2+a'^2) rows
    lap_rows = {k: v for k, v in rowsR.items() if k[2] > 0}
    print("  canonical image of the nabla^2 rows of the corrected table (nonzero, so dropping them changes the"
          " kernel):", not C.is_zero_canon(canon_rows(lap_rows)))
    print("  its s-type components (Phi_ps, Phi_ss), which a late-time truncation to (aa')^2(a^2+a'^2) rows loses:")
    cl_ = canon_rows(lap_rows)
    print("      Phi_ps =", cl_['ps'], ";  Phi_ss =", cl_['ss'])
    flat_limit_section(direct)


def flat_expansion(c):
    """Kernel/kappa^2 in units 1/(4pi)^4 from a canonical form (H restored), expanded at small H with
    p = aa', (a-a')^2 = H^2 Deta^2 p^2, y = p H^2 Dx^2, ln y = ln p + 2 ln H + 2 ln Dx, ln a + ln a' = ln p."""
    H, p, de, dx = sp.symbols('H p Deta Dx', positive=True)
    LH, Lp, Ldx = sp.symbols('lnH lnp lnDx')
    sub = {C.Y: p*H**2*dx**2, C.LYs: Lp + 2*LH + 2*Ldx, C.Lu: Lp/2, C.Lv: Lp/2}
    s = 2*p + H**2*de**2*p**2
    K = H**8*p*(p**2*c['pp'].subs(sub) + p*s*c['ps'].subs(sub) + s**2*c['ss'].subs(sub))
    K = sp.expand(K)
    out = {}
    for term in sp.Add.make_args(K):
        powH = sp.Poly(term, H).degree() if term.has(H) else 0
        out[powH] = out.get(powH, 0) + term/H**powH
    return {k: sp.factor(sp.expand(v)) for k, v in sorted(out.items())}


def flat_limit_section(direct):
    print("\n== (7) flat-space limit ==")
    import explicit62 as E
    tF = E.nine_terms(E.Phi)
    kflat = 3*tF[2] - tF[1] - tF[3] - tF[4] + tF[5] + tF[6] + tF[7] + tF[8] - 4*tF[9]
    print("  nine-term combination with all propagators flat vanishes at x != x':", sp.simplify(kflat) == 0)
    fe = flat_expansion(direct)
    print("  corrected (= direct) kernel, powers of H in conformal coordinates:", {k: v for k, v in fe.items()})
    cP = canon_rows(T.TABLE_VI_PRINTED)
    feP = flat_expansion(cP)
    print("  printed Table VI, coefficients of H^n for n < 2 (must vanish):")
    for k, v in feP.items():
        if k < 2:
            print(f"      H^{k}: {v}")


if __name__ == '__main__':
    main()
