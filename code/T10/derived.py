"""derived.py -- assemble(inputs): recompute every T10 target from the printed inputs.

Task T10 (audit of Papers A = arXiv:1409.7753v2, B = arXiv:1704.05880v3, C = arXiv:1708.01831v3):
counterterms for the rescaled conformally coupled scalar phi~ = a^(D/2-1) varphi, exactly in D.

What assemble(inputs) computes (all SymPy, exact, symbolic D):
  * 'O_check'      the operator identity a^s Box a^-s = a^-2 d^2 + xi R  (s = rescale_pow; 0 means it holds);
  * 'images'       coefficient vectors (S1..S9) of the rescaled images a^(s+2) Box^k (a^-s delta^D), k = 0,1,2;
  * 'inv_vertices' vertices (for phi~) of the invariant / noninvariant densities written for varphi:
                   J1 = 1/2 sqrt(-g)[(Box - xi R)varphi]^2, I1 = 1/2 sqrt(-g)(Box varphi)^2,
                   I2 = -1/2 H^2 sqrt(-g) g^{mu nu} d varphi d varphi, I3 = 1/2 H^4 sqrt(-g) varphi^2,
                   N1 = 1/2 a^(D-2) Box varphi Lap varphi, N2 = 1/2 a^(D-4)(Lap varphi)^2,
                   N3 = -1/2 H^2 a^(D-2) grad varphi . grad varphi       (KW07 (I.129), (I.144) normalisations);
  * 'closed_forms' True/False for the exact-D closed forms of these densities in terms of phi~
                   (Lagrangian level, with the discarded total derivatives written out);
  * 'printed_vertices' literal second variations (flat measure) of the printed Lagrangians P1..P4
                   (A (93), (102) = B (131), (135) = C (10));
  * 'basis_change' V(I1), V(J1), V(I2) as combinations of V(P1..P4), and the map from the printed
                   coefficients c_i to the invariant-basis coefficients;
  * 'symmetric'    the general symmetric (x <-> x') kernel in span(S1..S9): free parameters and constraints;
  * 'allowed'      the same after the flat-space-limit condition (no Lap Box, a^-2 Lap^2);
  * 'insertion_sign'  +1 if counterterm vertices are ADDED to -iM^2 (from the definition (14) and from (2));
  * 'bookkeeping'  for A, B, C: the insertion sign that their (123)/(152)/(34) + (128)/(171)-(172)/(40)-(41)
                   require, and the renormalized local family that follows with the printed and with the
                   literal vertices.

Sequential pass (corrected inputs): corrected_outputs() returns the results that later tasks must use, computed
from CORRECTED_INPUTS (printed_inputs.LEDGER_STATUS: no ledger entry changes the value of a T10 input, so
assemble(CORRECTED_INPUTS) == assemble(INPUTS); the frame entries T01-2a/2c only fix the reading of the
definition: vertices are second variations with respect to phi~ and enter -iM~^2).

Runtime: about 10 s (assemble is run twice in __main__).
"""
import sympy as sp
from common import (D, H, t, a, f, g, pt, XS, d0, lap, flat_box, flat_grad_sq, spatial_grad_sq,
                    make_box, EL, adjoint, canon, linear_equations, decompose, solve_checked, structures, STRUCT_NAMES,
                    fmt_vec)
from printed_inputs import INPUTS, CORRECTED_INPUTS, LEDGER_STATUS, PRINTED_LAGRANGIANS

half = sp.Rational(1, 2)


def _to_f(expr):
    """Replace the field pt by the test function f (keeps derivatives)."""
    return expr.replace(pt.func, f.func)


def vertex_vector(L, field, basis):
    """Literal second variation (flat measure) of the density L wrt field, decomposed on basis (in f)."""
    return decompose(_to_f(EL(L, field)), basis)


def assemble(inputs=INPUTS):
    out = {}
    box = make_box(inputs['box'])
    s = sp.sympify(inputs['rescale_pow'])
    sg = sp.sympify(inputs['sqrtg_pow'])
    gi = sp.sympify(inputs['ginv_pow'])
    xiR = sp.factor(sp.sympify(inputs['xi'])*sp.sympify(inputs['Rhat']))
    beta = sp.factor(xiR/H**2)
    out['xiR'] = xiR
    S = structures(box, f)                       # S1..S9 applied to f

    # 1. conformal operator identity  a^s Box a^-s = a^-2 d^2 + xi R
    out['O_check'] = sp.simplify(canon(a**s*box(a**(-s)*f) - (flat_box(f)/a**2 + xiR*f)))

    # 2. rescaled images a^(s+2) Box^k (a^-s delta)
    imgs = {}
    for k in range(3):
        G = a**(-s)*f
        for _ in range(k):
            G = box(G)
        imgs[k] = decompose(a**(s + 2)*G, S)
    out['images'] = imgs

    # 3. invariant / noninvariant densities of varphi, rewritten with varphi = a^-s phi~
    P = a**(-s)*pt
    dens = {
        'J1': half*a**sg*(box(P) - xiR*P)**2,
        'I1': half*a**sg*box(P)**2,
        'I2': -half*H**2*a**(sg + gi)*flat_grad_sq(P),
        'I3': half*H**4*a**sg*P**2,
        'N1': half*a**(sg + gi)*box(P)*lap(P),
        'N2': half*a**(sg + 2*gi)*lap(P)**2,
        'N3': -half*H**2*a**(sg + gi)*spatial_grad_sq(P),
    }
    out['inv_vertices'] = {k: vertex_vector(v, pt, S) for k, v in dens.items()}

    # 4. closed forms in phi~ (Lagrangian level, total derivatives explicit)
    fb = flat_box(pt)
    cf = {}
    cf['J1 = 1/2 a^-2 (d^2 pt)^2 (exact)'] = canon(dens['J1'] - half*fb**2/a**2, (pt,)) == 0
    cf['I1 = 1/2 a^-2 (d^2 pt + xiR a^2 pt)^2 (exact)'] = canon(dens['I1'] - half*(fb + xiR*a**2*pt)**2/a**2, (pt,)) == 0
    I2_exact = -half*H**2*flat_grad_sq(pt) - s*H**3*a*pt*d0(pt) + half*s**2*H**4*a**2*pt**2
    cf['I2 = -1/2 H^2 (d pt)^2 - s H^3 a pt d0 pt + 1/2 s^2 H^4 a^2 pt^2 (exact)'] = canon(dens['I2'] - I2_exact, (pt,)) == 0
    I2_red = -half*H**2*flat_grad_sq(pt) + half*s*(s + 1)*H**4*a**2*pt**2
    cf['I2 - [-1/2 H^2 (d pt)^2 + 1/2 s(s+1) H^4 a^2 pt^2] = -d0(1/2 s H^3 a pt^2)'] = \
        canon(dens['I2'] - I2_red + d0(half*s*H**3*a*pt**2), (pt,)) == 0
    cf['I3 = 1/2 H^4 a^2 pt^2 (exact)'] = canon(dens['I3'] - half*H**4*a**2*pt**2, (pt,)) == 0
    cf['N1 = 1/2 a^-2 (d^2 pt + xiR a^2 pt) Lap pt (exact)'] = canon(dens['N1'] - half*(fb + xiR*a**2*pt)*lap(pt)/a**2, (pt,)) == 0
    cf['N2 = 1/2 a^-2 (Lap pt)^2 (exact)'] = canon(dens['N2'] - half*lap(pt)**2/a**2, (pt,)) == 0
    cf['N3 = -1/2 H^2 grad pt . grad pt (exact)'] = canon(dens['N3'] + half*H**2*spatial_grad_sq(pt), (pt,)) == 0
    # printed P1 = 1/2 a^2 (Box pt)^2 against J1 + (D-1)(D-2) P2 - D(D-2) P4 + explicit currents
    Pr = PRINTED_LAGRANGIANS(box, a, pt, d0, lap, flat_grad_sq, spatial_grad_sq)
    cur0 = half*(D - 2)*H/a*(d0(pt)**2 + spatial_grad_sq(pt))
    curi = [-(D - 2)*H/a*d0(pt)*sp.diff(pt, xi) for xi in XS]
    rhs = half*fb**2/a**2 + (D - 1)*(D - 2)*Pr['P2'] - D*(D - 2)*Pr['P4'] + d0(cur0) + sum(sp.diff(c, xi) for c, xi in zip(curi, XS))
    cf['P1 = J1 + (D-1)(D-2) P2 - D(D-2) P4 + d0(J^0) + d_i(J^i)'] = canon(Pr['P1'] - rhs, (pt,)) == 0
    out['closed_forms'] = cf

    # 5. literal second variations of the printed Lagrangians
    PrF = PRINTED_LAGRANGIANS(box, a, f, d0, lap, flat_grad_sq, spatial_grad_sq)
    VP = {k: decompose(EL(v, f), S) for k, v in PrF.items()}
    out['printed_vertices'] = VP

    # 6. basis change
    cs = sp.symbols('x1:5')
    bc = {}
    okP = all(VP['P%d' % (i + 1)] is not None for i in range(4))
    for name in ('I1', 'J1', 'I2', 'I3', 'N3'):
        target = out['inv_vertices'][name]
        if not okP or target is None:
            bc[name] = None
            continue
        eqs = [sum(cs[i]*VP['P%d' % (i + 1)][j] for i in range(4)) - target[j] for j in range(9)]
        sol = solve_checked(eqs, cs)
        bc[name] = [sp.factor(sol[c]) for c in cs] if sol is not None else None
    out['basis_change'] = bc        # V(name) = sum_i bc[name][i] V(P_{i+1}); None = not in the span / not decomposable
    # coefficient map: sum c_i P_i = cI1*I1 + cI2*I2 + cI3*I3 + cN3*N3 (as actions, mod total derivatives)
    c1, c2, c3, c4 = sp.symbols('c1:5')
    yI = sp.symbols('y1:5')
    VI = [out['inv_vertices'][n] for n in ('I1', 'I2', 'I3', 'N3')]
    out['coeff_map'] = None
    if okP and all(v is not None for v in VI):
        eqs = []
        for j in range(9):
            lhs = c1*VP['P1'][j] + c2*VP['P2'][j] + c3*VP['P3'][j] + c4*VP['P4'][j]
            eqs.append(lhs - sum(yI[i]*VI[i][j] for i in range(4)))
        sol = solve_checked(eqs, yI)
        if sol is not None:
            out['coeff_map'] = {('I1', 'I2', 'I3', 'N3')[i]: sp.factor(sol[yI[i]]) for i in range(4)}

    # 7. symmetric kernels in span(S1..S9)
    ks = sp.symbols('k1:10')
    K = sum(k*Sj for k, Sj in zip(ks, S))
    Kg = K.replace(f.func, g.func)
    eqs = linear_equations(adjoint(K, f, g) - Kg, ks, funcs=(g,))
    sol = sp.solve(eqs, ks, dict=True)[0]
    free = [k for k in ks if k not in sol]
    out['symmetric'] = {'solution': {k: sp.factor(v) for k, v in sol.items()}, 'free': free, 'dim': len(free)}
    # 8. flat-space-limit condition: no Lap Box, no a^-2 Lap^2 (coefficients are pure numbers, Poincare violating)
    sol2 = sp.solve(eqs + [ks[6], ks[7]], ks, dict=True)[0]
    free2 = [k for k in ks if k not in sol2]
    out['allowed'] = {'solution': {k: sp.factor(v) for k, v in sol2.items()}, 'free': free2, 'dim': len(free2)}

    # 9. insertion sign of counterterm vertices
    rule = sp.sympify(inputs['vertex_rule'])            # -iM^2_ct = rule * delta^2 Delta S
    sign_from_14 = sp.simplify(rule/sp.I)              # relative to the printed 'i delta^2 Delta S'
    sign_from_2 = sp.simplify(-1/sp.sympify(inputs['eq2_sign']))  # eq2_sign*M^2_ct = d^2 Delta S  =>  -iM^2_ct = (-1/eq2_sign) i d^2 Delta S
    out['insertion_sign'] = {'from (14)': sign_from_14, 'from (2)': sign_from_2}

    # 10. bookkeeping
    out['bookkeeping'] = bookkeeping(VP)
    return out


def bookkeeping(VP):
    """Insertion sign required by the printed renormalization of A, B, C, and the renormalized local family.

    Local divergent part of -iM^2_reg = reg_sign * i kappa^2 * sum_j d_j S_j (printed parametrisation),
    counterterm contribution = sigma * i kappa^2 * sum_i c_i V_i with the printed choice of c_i.
    A: d1 = 0 (A (124)), d2 finite (A (125)), no divergent S5/S6 (Table III); divergent: d3, d4.
    B, C: d1..d5 divergent with d5 = 2(D-2) d1 (B (173), C (42)); with the literal vertices an S6
    divergence d6 is admitted and the value it must have for finiteness is solved for.
    """
    from printed_targets import VERTICES, BOOKKEEPING
    d = sp.symbols('d1:7')
    Dc = sp.symbols('Dc1:5')
    c = sp.symbols('c1:5')
    res = {}
    for paper, bk in BOOKKEEPING.items():
        reg = [sp.Integer(0)]*6
        for j in bk['structs']:
            reg[j - 1] = bk['reg_sign']*d[j - 1]
        if paper == 'A':
            choice = {c[i]: -d[i] + Dc[i] for i in range(4)}
            fixed = {d[0]: 0, d[4]: 0}
            divergent = [d[2], d[3]]
        else:
            choice = {c[0]: -d[0] + Dc[0], c[1]: -d[1] + (D - 2)*d[0] + Dc[1], c[2]: -d[2] + Dc[2], c[3]: -d[3] + Dc[3]}
            fixed = {d[4]: 2*(D - 2)*d[0]}
            divergent = [d[0], d[1], d[2], d[3]]
        entry = {}
        for label, vecs in (('printed vertices', [VERTICES[v] for v in bk['vertices']]),
                            ('literal vertices', [VP['P%d' % (i + 1)][:6] for i in range(4)])):
            for sigma in (+1, -1):
                regl = list(reg)
                if label == 'literal vertices' and paper != 'A':
                    regl[5] = bk['reg_sign']*d[5]
                tot = [sp.expand((regl[j] + sigma*sum(c[i]*vecs[i][j] for i in range(4))).subs(choice).subs(fixed))
                       for j in range(6)]
                keep = set(divergent) | ({d[5]} if (label == 'literal vertices' and paper != 'A') else set())
                div = [sp.expand(x.subs({k: 0 for k in Dc}).subs({dd: 0 for dd in d if dd not in keep})) for x in tot]
                need_d6 = None
                if label == 'literal vertices' and paper != 'A':
                    s6 = sp.solve(div[5], d[5])
                    need_d6 = sp.factor(s6[0]) if s6 else None
                    div = [sp.expand(x.subs(d[5], need_d6)) if need_d6 is not None else x for x in div]
                finite = all(sp.simplify(x) == 0 for x in div)
                ren = [sp.factor(x.subs({dd: 0 for dd in divergent}).subs(d[5], 0)) for x in tot]
                entry[(label, sigma)] = {'finite': finite, 'leftover_div': div, 'need_d6': need_d6,
                                         'renormalized': ren}
        res[paper] = entry
    return res


def corrected_outputs(R=None):
    """Machine-readable corrected outputs of T10 (sequential pass) for later tasks.
    Coefficient vectors are over S1..S9 = [a^2 Box^2, H^2 a^2 Box, H^4 a^2, H^2 Lap, H a d0 Box, H^3 a d0,
    Lap Box, a^-2 Lap^2, H a^-1 d0 Lap], all acting on delta^D(x-x'), multiplying i c_k kappa^2 (vertices) or
    i kappa^2 (self-mass), exact in D."""
    if R is None:
        R = assemble(CORRECTED_INPUTS)
    d = sp.symbols('d1:7')
    return {
        'insertion_rule': '-iM~^2_ren = -iM~^2_reg + sum_k i delta^2 Delta S_k/delta phi~ delta phi~\' (vertices ADDED); '
                          'sign from A (13)-(14), Fig. 1, T01 (4); value %s' % R['insertion_sign'],
        'literal_vertices': {k: v for k, v in R['printed_vertices'].items()},   # V[P1] = B (132); V[P2] corrects A (95)=B (133)
        'images': {k: v for k, v in R['images'].items()},                       # a^(D/2+1) Box^k (a^(1-D/2) .), k = 0, 1, 2 (times H^(4-2k) in V[I])
        'invariant_vertices': {k: R['inv_vertices'][k] for k in ('I1', 'I2', 'I3', 'J1', 'N3')},
        'basis_change': R['basis_change'],                                      # V[I] = sum_i x_i V[P_i]
        'coeff_map': R['coeff_map'],                                            # sum c_i P_i in the invariant basis
        'allowed_conditions': {'d5': 2*(D - 2)*d[0], 'd6': (D - 2)*(d[1] - (D - 2)*d[0]),
                               'excluded': ['Lap Box', 'a^-2 Lap^2', 'H a^-1 d0 Lap']},
        'symmetric_space_dim': R['symmetric']['dim'], 'allowed_space_dim': R['allowed']['dim'],
        'renormalized_family': R['bookkeeping']['B'][('literal vertices', +1)]['renormalized'],  # B, C convention
        'B_C_need_d6': R['bookkeeping']['B'][('literal vertices', +1)]['need_d6'],
    }


if __name__ == '__main__':
    import time
    t0 = time.time()
    r = assemble()
    print('xi R =', r['xiR'])
    print('a^s Box a^-s - (a^-2 d^2 + xi R) =', r['O_check'])
    for k, v in r['images'].items():
        print('H^%d x image k=%d: H^%d a^(D/2+1) Box^%d (a^(1-D/2) delta) = %s'
              % (4 - 2*k, k, 4 - 2*k, k, fmt_vec([sp.factor(H**(4 - 2*k)*x) for x in v])))
    print()
    for k, v in r['inv_vertices'].items():
        print('V(%s) = %s' % (k, fmt_vec(v)))
    print()
    for k, v in r['closed_forms'].items():
        print('closed form %-75s %s' % (k, v))
    print()
    for k, v in r['printed_vertices'].items():
        print('literal V(%s) = %s' % (k, fmt_vec(v)))
    print()
    for k, v in r['basis_change'].items():
        print('V(%s) = %s' % (k, ' + '.join('(%s) V(P%d)' % (x, i + 1) for i, x in enumerate(v) if x != 0) if v else 'not in span'))
    if r['coeff_map'] is not None:
        print('coefficient map  sum c_i P_i = ' + ' + '.join('[%s] %s' % (v, k) for k, v in r['coeff_map'].items()))
    print()
    print('symmetric kernels in span(S1..S9): dim =', r['symmetric']['dim'], ' free:', r['symmetric']['free'])
    for k, v in r['symmetric']['solution'].items():
        print('   %s = %s' % (k, v))
    print('with the flat-space-limit condition: dim =', r['allowed']['dim'], ' free:', r['allowed']['free'])
    for k, v in r['allowed']['solution'].items():
        print('   %s = %s' % (k, v))
    print()
    print('insertion sign (+1 = vertices added to -iM^2):', r['insertion_sign'])
    for paper, entry in r['bookkeeping'].items():
        for (label, sigma), e in entry.items():
            extra = ('  [needs d6 = %s]' % e['need_d6']) if e['need_d6'] is not None else ''
            print('%s, %-17s sigma=%+d: divergences cancel: %-5s renormalized (S1..S6) = %s%s'
                  % (paper, label, sigma, e['finite'], e['renormalized'] if e['finite'] else '-', extra))
    print()
    print('== sequential pass: corrected inputs ==')
    for k, v in LEDGER_STATUS.items():
        print('  %-12s %s' % (k, v))
    Rc = assemble(CORRECTED_INPUTS)
    keys = ['xiR', 'O_check', 'images', 'inv_vertices', 'closed_forms', 'printed_vertices', 'basis_change', 'coeff_map',
            'symmetric', 'allowed', 'insertion_sign']
    same = {k: (str(Rc[k]) == str(r[k])) for k in keys}
    print('  assemble(CORRECTED_INPUTS) == assemble(INPUTS) for', keys, ':', all(same.values()))
    co = corrected_outputs(Rc)
    print('  corrected outputs: insertion rule:', co['insertion_rule'])
    print('    allowed (pole parts): d5 =', co['allowed_conditions']['d5'], ', d6 =', co['allowed_conditions']['d6'],
          ', excluded:', co['allowed_conditions']['excluded'], '| dims', co['symmetric_space_dim'], co['allowed_space_dim'])
    print('    renormalized family (B, C convention, literal vertices), coefficients of i k^2 S1..S6:', co['renormalized_family'],
          '| needs d6 =', co['B_C_need_d6'])
    print('runtime %.1f s' % (time.time() - t0))
