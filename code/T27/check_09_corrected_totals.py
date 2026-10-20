"""
check_09_corrected_totals.py -- T27 (sequential pass): independent checks of the corrected total local coefficients
d_j = K { G T_j + R (q_j + p_j Pc) } (kinetic T23 + cross T25; representations R3 and R2).

(a) numerical Laurent data with mpmath (90 digits, D = 4 +- 1e-18), without any series expansion, compared with the
    exact formula used in derived.py (A, B + C gamma);
(b) sympy series at D = 4 + eps for the R3 totals of S2, S4, S6 (cross-check of derived.laurent_GR);
(c) the Erratum to Paper C, Eqs. (1) and (5) (PRD 98, 029903(E)): its d1 and d5.  Paper A contributes d1 = d5 = 0
    (T11), so these are pure Paper-B quantities; compared with the corrected totals (R3 and R2);
(d) x <-> x' symmetry relations of the corrected totals, exact in D (componentwise), and the absence of a d3 pole
    (shift symmetry of the kinetic part, T23 (6); no divergent cross c3, T25 (2)).
Expected: (a), (b) agree to the working precision / exactly; (c) the Erratum d1, d5 equal the corrected R3 values
in all three Laurent coefficients; (d) True.
Runtime: about 20 s.
"""
import mpmath as mp
import sympy as sp
from common import D, gE
import corrected_inputs as CI
import derived as DV

mp.mp.dps = 90
h = mp.mpf('1e-18')


def num_eval(c, Dv):
    T, q, p = c
    Tn = sp.lambdify(D, T, 'mpmath')(Dv) if sp.sympify(T).has(D) else mp.mpf(sp.N(T, 60))
    qn = sp.lambdify(D, q, 'mpmath')(Dv) if sp.sympify(q).has(D) else mp.mpf(sp.N(q, 60))
    pn = sp.lambdify(D, p, 'mpmath')(Dv) if sp.sympify(p).has(D) else mp.mpf(sp.N(p, 60))
    G = mp.gamma(Dv/2)/((Dv - 4)*(Dv - 3))
    R = mp.gamma(Dv - 1)/mp.gamma(Dv/2)
    Pc = mp.pi*mp.cot(mp.pi*Dv/2)
    return G*Tn + R*(qn + pn*Pc)


if __name__ == '__main__':
    print('check_09: corrected total d_j (units K = H^(D-4)/(4pi)^(D/2))')
    worst = mp.mpf(0)
    for rep in ('R3', 'R2'):
        cc = DV.corrected_components(rep)
        print('(a) numerical Laurent data, representation %s' % rep)
        for nm in CI.S_NAMES:
            c = cc[nm]['tot']
            if DV.czero(c):
                continue
            A, B, C = DV.laurent_GR(c)
            dp, dm = num_eval(c, 4 + h), num_eval(c, 4 - h)
            An = h*(dp - dm)/2
            Fn = (dp + dm)/2
            Fexact = mp.mpf(sp.N(B + C*gE, 60))
            err = max(abs(An - mp.mpf(sp.N(A, 60))), abs(Fn - Fexact))
            worst = max(worst, err)
            print('    %-3s A=%-7s B+C*gamma=%-22s | numeric A=%s finite=%s | max dev %s' % (
                nm, A, sp.nsimplify(B) + C*gE, mp.nstr(An, 15), mp.nstr(Fn, 15), mp.nstr(err, 3)))
    print('    largest deviation:', mp.nstr(worst, 3))

    print('(b) sympy series at D = 4 + eps, R3 totals:')
    eps = sp.Symbol('epsilon')
    cc = DV.corrected_components('R3')
    for nm in ('S2', 'S4', 'S6'):
        ex = DV.cexpr(cc[nm]['tot']).subs(D, 4 + eps)
        s = sp.expand(sp.series(ex, eps, 0, 1).removeO())
        A = sp.nsimplify(s.coeff(eps, -1))
        rest = sp.expand(s - A/eps)
        C = sp.nsimplify(rest.coeff(gE))
        B = sp.nsimplify(sp.expand(rest - C*gE))
        print('    %-3s series (A,B,C) = (%s, %s, %s) ; formula %s ; agree: %s' % (
            nm, A, B, C, DV.laurent_GR(cc[nm]['tot']), (A, B, C) == tuple(DV.laurent_GR(cc[nm]['tot']))))

    print('(c) Erratum (PRD 98, 029903(E)) Eqs. (1), (5) versus the corrected totals:')
    E1 = -(D - 2)/(2*(D - 4)*(D - 3)*(D - 1)) + gE/6
    E5 = -(D - 2)**2/((D - 4)*(D - 3)*(D - 1)) + sp.Rational(2, 3)*gE
    for lab, E, nm in (('d1', E1, 'S1'), ('d5', E5, 'S5')):
        le = DV.laurent_second(E)
        l3 = DV.laurent_GR(DV.corrected_components('R3')[nm]['tot'])
        l2 = DV.laurent_GR(DV.corrected_components('R2')[nm]['tot'])
        print('    %s: Erratum %s | corrected R3 %s | corrected R2 %s | Erratum = R3: %s' % (
            lab, le, l3, l2, tuple(le) == tuple(l3)))
    # exact closed forms: the corrected R3 brackets are exactly 8(D-1)/(D-2) x the printed (166), (170) brackets
    import printed_targets as PT
    for i, nm, lab in ((1, 'S1', '(166)'), (5, 'S5', '(170)')):
        ratio = sp.simplify(DV.corrected_components('R3')[nm]['tot'][0]/PT.DT_RATIONAL_BRACKET[i])
        print('    corrected R3 bracket / printed %s bracket = %s  (= kappa/kappa~, T18-1)' % (lab, sp.factor(ratio)))

    print('(d) symmetry relations (exact in D) and the d3 pole:')
    for rep in ('R3', 'R2'):
        out = DV.assemble_corrected(rep)
        print('    %s: total %s, kinetic %s, cross %s ; residue of d3: %s' % (
            rep, out['relations_total'], out['relations_K'], out['relations_X'], out['laurent']['S3']['tot'][0]))
