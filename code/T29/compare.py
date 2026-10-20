"""compare.py -- T29 (sequential pass): final comparison of the printed targets (printed_targets.PRINTED, the only
file holding targets) with (i) the derivation from the PRINTED inputs (printed_inputs.INPUTS; the reference for NEW
errors of Paper C's step) and (ii) the derivation from the CORRECTED inputs (corrected_inputs.CORRECTED_INPUTS).

For each target: printed value, derived values, agreement, verdict, and whether a discrepancy is NEW (made in the step
of Paper C / A / B audited here; ledger id T29-n) or INHERITED (ledger item named).
Verdict classes (style guide): confirmed, typo, absorbable, substantive, convention, fixed-by-erratum, erratum-wrong.
Runtime: ~10 s.
"""
import sympy as sp
import derived as dv
from printed_inputs import INPUTS, H, eps, Dc3, Dc4
from corrected_inputs import CORRECTED_INPUTS
from printed_targets import PRINTED

A, L = dv.A, dv.L


def eq_mod_const(x, y):
    """equal up to an additive constant (homogeneous a^0 piece)"""
    return sp.simplify(sp.diff(sp.expand(x - y).subs(L, sp.log(A)), A)) == 0


def main():
    rp = dv.assemble(INPUTS)
    rc = dv.assemble(CORRECTED_INPUTS)
    rows = []
    u0 = rc['tree_mode']
    ok23 = sp.simplify(u0 - sp.exp(-sp.I*dv.k*dv.eta)/sp.sqrt(2*dv.k)) == 0
    rows.append(('C (23) tree mode', PRINTED['C23_tree_mode'], str(u0), ok23, 'confirmed', '-'))
    c2, c1, c0 = rc['t_operator']
    rows.append(('C (27) coefficient of H d_t', PRINTED['C27_operator'][1], c1, PRINTED['C27_operator'][1] == c1,
                 'substantive', 'NEW T29-1'))
    pref = sp.simplify(dv.to_late(rc['t_source_prefactor']))
    rows.append(('C (27) source prefactor', PRINTED['C27_prefactor'], str(pref), str(pref) == '-1/a**2', 'confirmed', '-'))
    der1 = rc['particular']['c=1']
    der3 = rc['particular']['c=3']
    for lab, eq, n, P in dv.SOURCES_28_33:
        pv = PRINTED['C28_33'][lab]
        ok1 = eq_mod_const(pv, der1[lab])
        ok3 = eq_mod_const(pv, der3[lab])
        if ok3:
            verdict, tag = 'substantive (consequence of (27))', 'counted in T29-1'
        else:
            verdict, tag = 'substantive (wrong also for the printed operator)', 'NEW T29-2 (+ T29-1)'
        rows.append(('C %s source %s' % (eq, lab), str(pv), 'c=1: %s | c=3: %s' % (der1[lab], der3[lab]),
                     'c=1: %s, c=3: %s' % (ok1, ok3), verdict, tag))
    # (44)
    pv44 = PRINTED['C44_u1_bracket']                         # = sqrt(2k) u~1, printed
    u1c = rc['local_u1']
    u1p = rp['local_u1']
    rows.append(('C (44) sqrt(2k) u~1 (late), corrected inputs', str(pv44), str(u1c),
                 sp.simplify(u1c - pv44) == 0, 'absorbable', 'NEW T29-3 (label Dc4, sign); constant: inherited'))
    rows.append(('C (44) sqrt(2k) u~1 (late), printed inputs', str(pv44), str(u1p),
                 sp.simplify(u1p - pv44) == 0, '(first draft reference)', 'ln^2 a: inherited (T13-7b, T15-3, T23-4)'))
    sk = rc['sk']
    okSK = all(sk[kk] == 0 for kk in list(sk)[1:])
    rows.append(('C (15)-(18), A (131)-(132), B (178)', 'y++, y+-, y-+, y--', 'from Wightman function', okSK,
                 'confirmed; C prints "(x;x)"', 'NEW T29-5 (typo)'))
    rows.append(('C below (20), A before (131), B after (177): +- rule', str(PRINTED['C20_pm_rule_text']),
                 str(rc['sk_pm_rule']), False, 'typo (omission; C (49)-(55) use the full rule)', 'NEW T29-4'))
    rows.append(('A (130) = B (177) [C (9), (20)]: factor of -(1/6) R phi', PRINTED['A130_R_term_factor'],
                 'sqrt(-g) = a^4', False, 'typo (same omission as T01-2a)', 'NEW T29-6'))
    rows.append(('A (130) = B (177): frame of the kernel', 'unstated', "(aa')^{(D-2)/2} M~^2", False,
                 'convention', 'inherited T01-2c'))
    rows.append(('A (133) limits', str(PRINTED['A133_limits']), "('t_i','t') (positive frequency)", False, 'typo',
                 'NEW T29-7'))
    rows.append(('B (2) limits', str(PRINTED['B2_limits']), "('t_i','t')", True, 'confirmed', '-'))
    print('%-58s | %-36s | %-58s | %-22s | %-48s | %s' % ('target', 'printed', 'derived', 'agree', 'verdict',
                                                         'new / inherited'))
    print('-' * 250)
    for r in rows:
        print('%-58s | %-36s | %-58s | %-22s | %-48s | %s' % tuple(str(x) for x in r))
    print()
    brc, Dc3hat = dv.paper_bracket(u1c)
    brp, _ = dv.paper_bracket(u1p)
    print('paper form u~_local ~ (1/sqrt(2k)){1 - kappa^2 H^2/(2^4 pi^2) [bracket]},  Delta_c3hat = 16 pi^2 Delta c3:')
    print('   printed (44)                         : bracket = (Delta c4 - 3/4)*L')
    print('   corrected inputs, derived operator   : bracket =', brc)
    print('   corrected inputs, printed operator   : bracket =', dv.paper_bracket(dv.late_u1_local(CORRECTED_INPUTS,
                                                                                                'L', 3)[1])[0])
    print('   printed inputs (first draft), c = 1  : bracket =', brp)
    for nm, br in dv.step_reference().items():
        print('   step reference %-38s: bracket = %s' % (nm, br))
    # structural agreement of printed and corrected (44): both a single ln a with an arbitrary coefficient
    deg_c = sp.Poly(sp.expand(brc), L).degree()
    print('   corrected bracket: degree in ln a = %d, coefficient depends on the arbitrary Delta c3: %s'
          % (deg_c, sp.diff(brc, Dc3hat) != 0))
    print('   printed bracket  : degree in ln a = 1, coefficient depends on the arbitrary Delta c4 (whose term falls as '
          'k^2/a^2 at late times)')
    print('   => equal families {1 + C kappa^2 H^2 ln a, C arbitrary}; the printed label (Delta c4), the sign in front of the '
          'counterterm and the constant (-3/4 vs +2) differ: absorbable into Delta c3 (T29-3).')


if __name__ == '__main__':
    main()
