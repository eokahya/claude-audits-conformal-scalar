"""
check_10_nonlocal_total.py -- T27 (sequential pass): the finite nonlocal part of the TOTAL kinetic + cross result
(B (165)/(174)) at D = 4 and x != x', exactly (canonical forms, all points at once).

Steps
  (0) self-tests of the copied calculus (Box f(y) = Bop f, Lap f(y) = p P f + s Q f);
  (1) direct kinetic kernel from the nine terms of B (62)   -> must equal T24's closed form;
  (2) direct cross kernel from the twelve terms of B (104) -> must equal T26's closed form (per kappa kappa~);
  (3) corrected Table VI (T24, representation R) and corrected Table X (T26: canonical, R3, R2) -> the closed forms;
  (4) TOTAL in units kappa^2 H^4/(4pi)^4:  Table VI + w Table X with w = kappa kappa~/kappa^2 = 1/12 (T18-1):
        combined corrected table (kinetic R rows + w x cross canonical rows) = direct kinetic + w x direct cross;
  (5) the PRINTED (174) nonlocal part, printed Table VI + w_X x printed Table X, for
        w_X = 1/144 (paper-consistent conversion of the kappa~^2 header to kappa^2: (D-2)^2/(8(D-1))^2),
        w_X = 1    (printed factor (8(D-1)/(D-2))^2 with Table X carrying its kappa~^2 header, the literal reading),
        w_X = 144  (printed factor applied to the entries in a common kappa^2 unit),
      compared with the corrected total.  Informational: the printed tables carry inherited errors (T24, T26).
Expected result: (0)-(4) exact agreement; (5) every printed variant differs from the corrected total.
Runtime: about 30-60 s (sympy).
"""
import sympy as sp
import canon as C
import corrected_inputs as CI
import printed_inputs as PI

X = CI.x
W = sp.Rational(1, 12)      # (D-2)/(8(D-1)) at D = 4

OPS_KEY = {PI.OPS[0]: ('aa3', 3, 0), PI.OPS[1]: ('aa3', 2, 0), PI.OPS[2]: ('aa3', 1, 0), PI.OPS[3]: ('aa3', 0, 0),
           PI.OPS[4]: ('aa2s', 3, 0), PI.OPS[5]: ('aa2s', 2, 0), PI.OPS[6]: ('aa2s', 1, 0), PI.OPS[7]: ('aa2s', 0, 0),
           PI.OPS[8]: ('aa2', 0, 1), PI.OPS[9]: ('aa2', 1, 1), PI.OPS[10]: ('aa2', 2, 1),   # printed 'H^2 Lap Box^2' (T24-5)
           PI.OPS[11]: ('aa1s', 0, 1), PI.OPS[12]: ('aa1s', 1, 1), PI.OPS[13]: ('aa1', 0, 2)}


def canon_of_rows(rows, lnaa=None):
    return C.canonical(C.rows_expr(rows, X, lnaa))


def closed_to_canon(cl):
    return {k: sp.expand(cl[k].subs(CI.Yc, C.Y)) for k in ('pp', 'ps', 'ss')}


def same(c1, c2):
    return C.is_zero_canon(C.canon_diff(c1, c2))


if __name__ == '__main__':
    print('check_10: finite nonlocal part of the total kinetic + cross result (D = 4, x != x\')')
    print('(0) calculus self-tests: Box = Bop:', C.box_matches_Bop(), '; Lap = pP + sQ:', C.lap_matches_PQ())

    kn, kl = C.kinetic_direct_kernel()
    cK = C.canonical(kn + kl)
    clK = closed_to_canon(CI.CLOSED_KIN)
    print('(1) direct kinetic kernel (per kappa^2, units N^2):', C.canon_str(cK))
    print('    = T24 closed form:', same(cK, clK), '; antisymmetric remainder:', cK['anti'])

    xn, xl = C.cross_direct_kernel()
    cX = C.canonical(xn + xl)
    clX = closed_to_canon(CI.CLOSED_CROSS)
    print('(2) direct cross kernel (per kappa kappa~, units N^2):', C.canon_str(cX))
    print('    = T26 closed form:', same(cX, clX), '; antisymmetric remainder:', cX['anti'])

    cVI = canon_of_rows(CI.TABLE_VI_CORR)
    print('(3) corrected Table VI (R) = direct kinetic kernel:', same(cVI, cK))
    for rep in ('canonical', 'R3', 'R2'):
        cXr = canon_of_rows(CI.TABLE_X_CORR[rep])
        print('    corrected Table X (%s) = direct cross kernel:' % rep, same(cXr, cX))

    # (4) total
    comb = dict(CI.TABLE_VI_CORR)
    for k, v in CI.TABLE_X_CORR['canonical'].items():
        comb[k] = sp.expand(comb.get(k, 0) + W*v)
    print('(4) combined corrected table, units kappa^2 H^4/(4pi)^4 (kinetic R rows + (1/12) x cross canonical rows):')
    for k in CI.ROW_ORDER:
        if k in comb and comb[k] != 0:
            print('      %-28s %s' % (CI.ROW_LABEL[k], sp.collect(sp.expand(comb[k]), [sp.log(X)])))
    cT = canon_of_rows(comb)
    cDirect = C.canon_add(cK, cX, W)
    print('    canonical form of the combined table:', C.canon_str(cT))
    print('    = direct kinetic + (1/12) direct cross:', same(cT, cDirect))
    print('    total closed form: -(kappa^2 H^8/(4pi)^4)[512 (aa\')^3/y^3 + 512 (aa\')^3/y^4 + 1920 (aa\')^2 (a-a\')^2/y^4]')
    tot_closed = {'pp': 3328/C.Y**4 - 512/C.Y**3, 'ps': -1920/C.Y**4, 'ss': sp.Integer(0)}
    print('      (Phi_pp, Phi_ps, Phi_ss) = (3328/y^4 - 512/y^3, -1920/y^4, 0):', same(cT, tot_closed))
    # same in the coordinates (Dx, Deta): y = aa' H^2 Dx^2, a - a' = H aa' (eta - eta')
    a, ap, Hs, Dx2, Deta = sp.symbols('a ap H Dx2 Deta', positive=True)
    yv = a*ap*Hs**2*Dx2
    ker = -(Hs**8)*(512*(a*ap)**3/yv**3 + 512*(a*ap)**3/yv**4 + 1920*(a*ap)**2*(Hs*a*ap*Deta)**2/yv**4)
    target = -(512*Hs**2/Dx2**3 + 512/(a*ap*Dx2**4) + 1920*Hs**2*Deta**2/Dx2**4)
    print('    = -(kappa^2/(4pi)^4)[512 H^2/Dx^6 + 512/(aa\' Dx^8) + 1920 H^2 Deta^2/Dx^8]:',
          sp.simplify(ker - target) == 0)

    # (5) printed (174)
    pVI = {OPS_KEY[k]: v for k, v in PI.TABLE_VI.items()}
    pX = {OPS_KEY[k]: v for k, v in PI.TABLE_X.items()}
    cPVI = canon_of_rows(pVI, PI.lnaa)
    cPX = canon_of_rows(pX, PI.lnaa)
    print('(5) printed tables (canonical forms; Lu, Lv = ln a, ln a\'; LYs = ln y):')
    print('    printed Table VI:', C.canon_str(cPVI))
    print('    printed Table X :', C.canon_str(cPX))
    for lab, w in (('1/144 (paper-consistent conversion)', sp.Rational(1, 144)),
                   ('1 (literal reading of the printed factor)', 1), ('144 (common-unit reading)', 144)):
        c = C.canon_add(cPVI, cPX, w)
        d = C.canon_diff(c, cT)
        print('    printed VI + w_X printed X, w_X = %-42s equals corrected total: %s' % (lab, C.is_zero_canon(d)))
        print('        printed - corrected:', C.canon_str(d))
