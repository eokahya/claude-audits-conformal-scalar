"""
check_laurent.py -- T25: Laurent expansions of the cross d_i ((160)-(164) of Paper B, arXiv:1704.05880v3).

Purpose
    The paper writes each coefficient in two forms, keeping H^(D-4)/(4pi)^(D/2) unexpanded,
        d_i = Gamma(D/2)/((D-4)(D-3)) b_i(D)                      (closed form)
            = R_i(D)/(D-4) + g_i gamma_E + O(D-4)                 (second form),
    and Gamma(D/2) = (D-2)/2 - gamma_E (D-4)/2 + O((D-4)^2), so the forms agree iff R_i = (D-2) b_i/(2(D-3)) + O(D-4)
    and g_i = -b_i(4)/2.

Checks
  (A) Gamma(D/2) = (D-2)/2 - gamma_E (D-4)/2 + O((D-4)^2).
  (B) internal consistency of the two PRINTED forms of (160)-(164) (exact series at D = 4), and the effect of
      restoring 1/((D-3)(D-1)) in (163).
  (C) step check: the d_i from the printed Totals (paper's weight) in both forms.
  (D) corrected d_i (R2 and the complete R3 bookkeeping; weight kappa kappa~/kappa^2 kept in D dimensions;
      T19-3 and, for R3, T18 shares): strict Laurent series (residue, finite part) from derived.py, tested
      numerically with mpmath at D = 4 + 10^-k against the closed forms (the difference must fall like 10^-k).
Expected: (B) d1, d2, d5 consistent; d3 inconsistent in the gamma_E term (printed -17/9, bracket -17/36);
    d4: printed gamma_E coefficient 55/108 matches only with 1/((D-3)(D-1)) restored; (C), (D) consistent.
Runtime: about 30 s.
Run:  python3 check_laurent.py
"""
import mpmath as mp
import sympy as sp

import printed_targets as PT
import derived as DV

D = DV.D
eps = sp.Symbol('epsilon')
gE = sp.EulerGamma


def series_residual(bracket, pole_num, gcoef, order=1):
    closed = sp.gamma(D / 2) * bracket / ((D - 4) * (D - 3))
    laurent = pole_num / (D - 4) + gcoef * gE
    ser = sp.series((closed - laurent).subs(D, 4 + eps), eps, 0, order).removeO()
    return sp.simplify(ser.coeff(eps, -1)), sp.simplify(ser.coeff(eps, 0))


def numeric(f_closed, residue, finite, k):
    mp.mp.dps = 40
    Dv = mp.mpf(4) + mp.mpf(10)**(-k)
    fc = sp.lambdify(D, f_closed, 'mpmath')
    fin = sp.lambdify([], finite.subs(gE, sp.Symbol('gE')).subs(sp.Symbol('gE'), sp.Float(mp.euler, 40)), 'mpmath')
    return fc(Dv) - (mp.mpf(sp.Rational(residue).p) / sp.Rational(residue).q / (Dv - 4) + fin())


def main():
    print('(A) Gamma(D/2) near D=4:', sp.series(sp.gamma((4 + eps) / 2) - (2 + eps) / 2 + gE * eps / 2, eps, 0, 2))
    print('(B) printed (160)-(164): closed form minus second form  [coefficients of 1/(D-4) and (D-4)^0]')
    for i in range(1, 6):
        cm1, c0 = series_residual(PT.D_BRACKET[i], PT.D_POLE_NUMERATOR[i], PT.D_GAMMA[i])
        b4 = sp.simplify(PT.D_BRACKET[i].subs(D, 4))
        print('   d%d: residual 1/(D-4): %-6s (D-4)^0: %-22s | gamma coefficient implied by the printed bracket: %s'
              ' (printed %s)' % (i, cm1, c0, -b4 / 2, PT.D_GAMMA[i]))
    b4fix = sp.simplify((PT.D_BRACKET[4] / ((D - 3) * (D - 1))).subs(D, 4))
    print('   d4 with 1/((D-3)(D-1)) restored in the bracket: implied gamma coefficient = %s (printed %s)'
          % (-b4fix / 2, PT.D_GAMMA[4]))
    cm1, c0 = series_residual(PT.D_BRACKET[4] / ((D - 3) * (D - 1)), PT.D_POLE_NUMERATOR[4] / ((D - 3) * (D - 1)),
                              PT.D_GAMMA[4])
    print('   d4 with 1/((D-3)(D-1)) restored in both printed forms: residual 1/(D-4): %s, (D-4)^0: %s' % (cm1, c0))
    print('(C) step check (printed Totals, weight (kappa~/kappa)^2): second form R = (D-2) b/(2(D-3)), g = -b(4)/2')
    res = DV.assemble(DV.variant_inputs('printed'))
    for i in range(1, 7):
        b = res['d'][i]['bracket']
        R = sp.factor((D - 2) * b / (2 * (D - 3)))
        g = -sp.simplify(b.subs(D, 4)) / 2
        cm1, c0 = series_residual(b, R, g)
        print('   d%d: R = %s ; g = %s ; residual: %s, %s' % (i, R, g, cm1, c0))
    print('(D) corrected d_i: strict Laurent series and mpmath test (closed - Laurent at D = 4 + 10^-k, k = 3..6)')
    for name in ('corrected', 'R3_full'):
        r = DV.assemble(DV.variant_inputs(name))
        print('   %s' % r['label'])
        for i, dd in r['d'].items():
            if dd['table_total'] == 0 and dd['share'] == 0:
                continue
            vals = ['%.2e' % float(abs(numeric(dd['closed'], dd['residue'], dd['finite'], k))) for k in (3, 4, 5, 6)]
            print('     d%d [%s]: residue %-6s finite %-28s | %s' % (i, dd['struct'], dd['residue'], dd['finite'], vals))


if __name__ == '__main__':
    main()
