"""check_05_diagnosis.py -- T26 diagnosis of the differences between the derived and the printed Table X.

(A) Input check of Table II against the printed (112) (Paper B p. 14): convert (112) to x = y/4 at D = 4 with
    F = H^2/((4pi)^2 x), (i) with the paper's own y-calculus ((84): I[f] = Int dy; y F' = y dF/dy) and (ii) with
    d/dx and Int dx while the explicit factors of y are kept.  Which one gives the printed Table II?
(B) Effective Totals implied by the printed rows, family by family: the D = 4 coefficients (c1, c2, e) of the
    Totals (or their family sums, for gamma3 and eps3 which feed two families) are unknowns; the printed row
    coefficients (ln(x)/x and 1/x parts, plus the rows that must vanish) are the equations.  Inconsistent systems
    mean that no Totals of the printed form can produce the printed rows.
(C) Single-change scan: one printed input changed at a time (each D = 4 coefficient c1, c2, e of each Total times
    0, -1, 2, 1/2; each Table II entry times 0, -1, 2; Table II replaced by its variants; one operator's sign
    flipped; alternative splittings of gamma3 and eps3) -> number of rows of the printed Table X reproduced.
Inputs: printed_inputs, printed_targets (comparison), derived.assemble, variants_inputs.
Expected: (A) x-calculus reproduces the printed Table II, y-calculus does not; (B) the (aa')^3 and (aa')^2 Lap
families are inconsistent, the other three require Totals different from the printed ones; (C) no single change
reproduces more than 3 of the 13 rows (4 when the delta and zeta signs are flipped together; baseline 2).
Runtime ~1 s.
"""
import itertools
import sympy as sp
import printed_inputs as PI
import printed_targets as PT
import derived as DV
import variants_inputs as VI

x = PI.x
R = sp.Rational
lam, om, lnx = sp.log(x)/x, 1/x, sp.log(x)

print('== (A) Table II from the printed (112) ==')
yv, H = sp.symbols('yv H', positive=True)
F = H**2/(4*sp.pi**2*yv)                          # F(y) at D = 4, = H^2/((4pi)^2 x) with x = y/4
pref = H**2/(8*sp.pi**2)                          # kappa~^2 dropped
unit = H**4/(4*sp.pi)**4                          # Table II unit (the operator carries its own H^4 or H^2)
calc = {}
# y-calculus: d/dy, Int dy;  x-calculus: d/dx, Int dx with the explicit y kept (y = 4x)
xs = sp.Symbol('xs', positive=True)
Fx = F.subs(yv, 4*xs)
yFp = {'y': (yv*sp.diff(F, yv)).subs(yv, 4*xs), 'x': 4*xs*sp.diff(Fx, xs)}
IF = {'y': sp.integrate(F, yv).subs(yv, 4*xs), 'x': sp.integrate(Fx, xs)}
for c in ('y', 'x'):
    t3 = sp.simplify(pref*24*(5*Fx + 2*yFp[c])/unit)                  # (aa')^3 H^4
    t2s = sp.simplify(pref*24*yFp[c]/unit)                            # (aa')^2(a^2+a'^2) H^4
    t2 = sp.expand(sp.simplify(pref*(-12)*IF[c]/unit*H**2/H**2))      # (aa')^2 H^2 Lap  (constant drops under Lap)
    t1s = sp.simplify(pref*(-4)*Fx/unit)                              # (aa')(a^2+a'^2) H^2 Lap
    calc[c] = {('p3', 0, 0): t3, ('p2s', 0, 0): t2s, ('p2', 0, 1): sp.expand_log(t2, force=True), ('p1s', 0, 1): t1s}
for c, name in (('y', 'y-calculus (paper\'s (84))'), ('x', 'x-calculus, explicit y kept')):
    d = {k: sp.expand(v.subs(xs, x)) for k, v in calc[c].items()}
    d[('p2', 0, 1)] = sp.expand(d[('p2', 0, 1)] - d[('p2', 0, 1)].subs(sp.log(x), 0))   # drop the constant (Lap kills it)
    same = all(sp.simplify(d[k] - PI.TABLE_II[k]) == 0 for k in PI.TABLE_II)
    print('  %-30s: %s  -> equals printed Table II: %s' % (name, {DV.label(k): DV.fmt(v) for k, v in d.items()}, same))
    if c == 'y':
        print('     equals variants_inputs.TABLE_II_Y:', all(sp.simplify(d[k] - VI.TABLE_II_Y[k]) == 0 for k in d))

print('== (B) effective Totals implied by the printed rows, family by family ==')
syms = {}


def S(name):
    if name not in syms:
        syms[name] = sp.Symbol(name)
    return syms[name]


def rep_sym(c1, c2, e):
    """Symbolic version of derived.total_rep (printed (145), (146); units U): {j: (lam coef, om coef)}."""
    return {2: (-2*c1, 0), 1: (8*c1 - 16*c2, -2*c1), 0: (-8*c1 + 32*c2, 4*c1 - 16*c2 + 64*e)}


FAMILY_OPS = {          # family -> list of (unknown-prefix, nBox of the operator, weight)
    ('p3', 0): [('alpha', 2, 1), ('beta1', 1, 1), ('G13', 0, 1)],       # G13 = gamma1 + 2 gamma3 (family sums)
    ('p2s', 0): [('beta2', 1, 1), ('G23', 0, 1)],                       # G23 = gamma2 + gamma3
    ('p2', 1): [('E13', 0, 1)],                                         # E13 = eps1 + 2 eps3
    ('p1s', 1): [('delta', 1, 1), ('E23', 0, 1)],                       # E23 = eps2 + eps3
    ('p1', 2): [('zeta', 0, 1)],
}
PRINTED_VALUES = {
    'alpha': (0, 0, 0), 'beta1': (0, R(-3, 2), R(-3, 2)), 'beta2': (R(-1, 2), R(-3, 8), 0),
    'G13': (R(-29, 2) + 2*R(11, 4), R(159, 8) + 2*R(-7, 8), R(3, 32)), 'G23': (R(19, 4) + R(11, 4), -8 + R(-7, 8), 0),
    'E13': (0, R(1, 4) + 2*R(-11, 12), 2*R(9, 8)), 'delta': (0, 0, R(-1, 16)), 'E23': (0, R(1, 6) + R(-11, 12), R(3, 4) + R(9, 8)),
    'zeta': (0, 0, R(-1, 16)),
}
for fam, ops in FAMILY_OPS.items():
    astr, nl = fam
    eqs = {}
    unknowns = []
    for (pre, nb, w) in ops:
        c1, c2, e = S(pre + '_c1'), S(pre + '_c2'), S(pre + '_e')
        unknowns += [c1, c2, e]
        for j, (cl, co) in rep_sym(c1, c2, e).items():
            key = (astr, nb + j, nl)
            l0, o0 = eqs.get(key, (0, 0))
            eqs[key] = (l0 + w*cl, o0 + w*co)
    equations = []
    for key, (cl, co) in eqs.items():
        target = sp.expand(PT.TABLE_X.get(key, 0) - PI.TABLE_II.get(key, 0))
        tc = DV.coeffs(target)
        equations += [sp.expand(cl - tc.get('lam', 0)), sp.expand(co - tc.get('om', 0))]
    equations = [q for q in equations if q != 0]
    sol = sp.linsolve(equations, unknowns)
    printed_ok = all(sp.simplify(q.subs({S(p + s_): PRINTED_VALUES[p][i] for (p, _, _) in ops
                                         for i, s_ in enumerate(('_c1', '_c2', '_e'))})) == 0
                     for q in equations)
    print('  family %-18s Lap^%d: unknowns %s' % (PI.ASTRUCT_TEXT[astr], nl, [str(u) for u in unknowns]))
    if sol == sp.EmptySet:
        print('     -> INCONSISTENT: no Totals of the printed form reproduce the printed rows of this family')
    else:
        (s0,) = list(sol)
        print('     -> solution:', {str(u): sp.nsimplify(v) for u, v in zip(unknowns, s0)})
        print('     printed D=4 values:', {p: PRINTED_VALUES[p] for (p, _, _) in ops})
    print('     printed Totals reproduce this family:', printed_ok)

print('  note: in the (aa\')^2(a^2+a\'^2) family, with the printed beta2 Total (c2 = -3/8) the solution needs')
print('        gamma2+gamma3: c1 sum = 15 (printed 15/2) and c2 sum = -33/8 (printed -71/8);')
g2_304 = PI.at4(VI.TOTALS_GAMMA2_304['gamma2']['c2'])
print('        with the Table XXV constant read as +304, c2(gamma2) =', g2_304, ', so c2 sum =', g2_304 + R(-7, 8),
      '(= -33/8: the T25 reading)')
rr = DV.assemble({'totals': {**{k: dict(v) for k, v in VI.TOTALS_GAMMA2_304.items()},
                             'gamma2': dict(VI.TOTALS_GAMMA2_304['gamma2'], c1=2*PI.TOTALS['gamma2']['c1']),
                             'gamma3': dict(PI.TOTALS['gamma3'], c1=2*PI.TOTALS['gamma3']['c1'])}})['rows']
print('        +304 together with doubled c1 of gamma2 and gamma3 reproduces printed rows 5-8:',
      all(sp.expand(rr.get(k, 0) - PT.TABLE_X[k]) == 0 for k in PT.TABLE_X_ORDER[4:8]))

print('== (C) single-change scan (number of the 13 printed rows reproduced; baseline = derived V0) ==')


def n_agree(rows, target=PT.TABLE_X):
    return sum(1 for k in PT.TABLE_X_ORDER if sp.expand(rows.get(k, 0) - target[k]) == 0)


base = DV.assemble()['rows']
print('  baseline V0 reproduces', n_agree(base), 'rows of B Table X and', n_agree(base, PT.C_TABLE_III),
      'rows of C Table III')
results = []
for X in PI.ORDER_X:
    for p in ('c1', 'c2', 'e'):
        v = PI.at4(PI.TOTALS[X][p]) if p != 'e' else sp.sympify(PI.TOTALS[X][p])
        if v == 0:
            continue
        for m in (0, -1, 2, R(1, 2)):
            tot = {k: dict(t) for k, t in PI.TOTALS.items()}
            tot[X][p] = m*v
            rr = DV.assemble({'totals': tot})['rows']
            results.append((n_agree(rr), n_agree(rr, PT.C_TABLE_III), '%s.%s x %s' % (X, p, m)))
    rr = DV.assemble({'cN': {X: -1}})['rows']
    results.append((n_agree(rr), n_agree(rr, PT.C_TABLE_III), 'sign of %s flipped' % X))
for key in PI.TABLE_II:
    for m in (0, -1, 2):
        t2 = dict(PI.TABLE_II)
        t2[key] = m*t2[key]
        rr = DV.assemble({'tableII': t2})['rows']
        results.append((n_agree(rr), n_agree(rr, PT.C_TABLE_III), 'Table II %s x %s' % (DV.label(key), m)))
for name, t2 in (('Table II = y-calculus of (112)', VI.TABLE_II_Y), ('Table II = T19', VI.TABLE_II_T19),
                 ('Table II omitted', {})):
    rr = DV.assemble({'tableII': t2})['rows']
    results.append((n_agree(rr), n_agree(rr, PT.C_TABLE_III), name))
rr = DV.assemble({'totals': VI.TOTALS_GAMMA2_304})['rows']
results.append((n_agree(rr), n_agree(rr, PT.C_TABLE_III), 'Table XXV constant -304 -> +304 (T25 reading)'))
splits = {'gamma3 -> gamma1 + gamma2': {'gamma3': [('p3', 0, 0, 1), ('p2s', 0, 0, 1)]},
          'gamma3 -> 2 gamma1 + 2 gamma2': {'gamma3': [('p3', 0, 0, 2), ('p2s', 0, 0, 2)]},
          'gamma3 -> gamma2 only': {'gamma3': [('p2s', 0, 0, 1)]},
          'eps3 -> eps1 + eps2': {'eps3': [('p2', 0, 1, 1), ('p1s', 0, 1, 1)]},
          'eps3 -> 2 eps1 + 2 eps2': {'eps3': [('p2', 0, 1, 2), ('p1s', 0, 1, 2)]},
          'eps3 -> eps2 only': {'eps3': [('p1s', 0, 1, 1)]}}
for name, change in splits.items():
    ops = dict(PI.OPERATORS_D4)
    ops.update(change)
    rr = DV.assemble({'operators': ops})['rows']
    results.append((n_agree(rr), n_agree(rr, PT.C_TABLE_III), name))
results.sort(key=lambda t: (-t[0], t[2]))
print('  %d single changes tried; best ones (rows of B Table X, rows of C Table III, change):' % len(results))
for r_ in results[:12]:
    print('    %2d  %2d  %s' % r_)
print('  maximum number of B Table X rows reproduced by a single change:', results[0][0])
print('  pairs of sign flips (delta, zeta) together:',
      n_agree(DV.assemble({'cN': {'delta': -1, 'zeta': -1}})['rows']), 'rows')
best_pairs = []
for X1, X2 in itertools.combinations(PI.ORDER_X, 2):
    rr = DV.assemble({'cN': {X1: -1, X2: -1}})['rows']
    best_pairs.append((n_agree(rr), X1, X2))
best_pairs.sort(key=lambda t: -t[0])
print('  best two-operator sign flips:', best_pairs[:4])

print('== (D) representation-invariant content per family (the decomposition into rows is not unique) ==')
# At x != x', Bx W = 2 W, and as distributions Box(1/y) = 2H^2/y + (delta term): moving W between rows of one
# family (Bx^n W <-> 2^n W) changes only local terms.  Bx^n L = 2^n L + (log-free powers), and the Bx^n L are
# linearly independent, so each L coefficient p_n is invariant, while for W only Q = sum_n 2^n q_n is invariant
# (Lap families: Lap does not act on functions of y alone, but Lap commutes with Box, so the same holds inside).
def invariants(rows):
    fam = {}
    for (astr, nb, nl), g in rows.items():
        g2 = sp.expand(g - PI.TABLE_II.get((astr, nb, nl), 0))
        c = DV.coeffs(g2)
        d = fam.setdefault((astr, nl), {'p': {}, 'Q': 0})
        if c.get('lam', 0) != 0:
            d['p'][nb] = c['lam']
        d['Q'] += 2**nb*c.get('om', 0)
    return fam


inv = {name: invariants(rr) for name, rr in (('derived', base), ('printed', PT.TABLE_X), ('C', PT.C_TABLE_III))}
for fam in sorted(inv['derived'], key=str):
    print('  family %-18s Lap^%d:' % (PI.ASTRUCT_TEXT[fam[0]], fam[1]))
    for name in ('derived', 'printed', 'C'):
        d = inv[name].get(fam, {'p': {}, 'Q': 0})
        print('     %-8s L coefficients p_n (n = Box power) = %-40s W invariant Q = %s' % (
            name, dict(sorted(d['p'].items(), reverse=True)), d['Q']))
