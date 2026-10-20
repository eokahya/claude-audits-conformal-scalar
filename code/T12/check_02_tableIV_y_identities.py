"""check_02_tableIV_y_identities.py -- exact pointwise test of Table IV at D = 4, reduced to identities in y.

Paper A = arXiv:1409.7753v2, Table IV (p. 16) against the Totals of Tables IX-XIX (pp. 22-27).

Idea.  Away from coincidence the local terms vanish and the localization identities hold pointwise, so
      (aa') sum_X X[f_X(y)]  (Totals at D = 4: (1/y)^(D-k) -> y^-(4-k))
must equal the 13 Table IV operators acting on their functions.  On functions of y, Box acts as H^2 L with
L f = (4y - y^2) f'' + 4(2 - y) f' (D = 4; verified in explicit coordinates in check_01 (A)).  Grouping by the
independent a-structures and by the presence of Lap gives five exact one-variable identities:
   (aa')^3          : L^2 f_alpha + L f_beta1 + f_gamma1 + 2 f_gamma3  =  L^3 g1 + L^2 g2 + L g3 + g4
   (aa')^2(a^2+a'^2): L f_beta2 + f_gamma2 + f_gamma3                 =  L^3 g5 + L^2 g6 + L g7 + g8
   (aa')^2 H^2 Lap  : f_eps1 + 2 f_eps3                                =  g9 + L g10          (up to a constant)
   (aa')(a^2+a'^2) H^2 Lap : L f_delta + f_eps2 + f_eps3               =  g11 + L g12         (up to a constant)
   (aa') Lap^2      : f_zeta                                           =  g13                 (up to a linear fn)
(gamma3 = 2 gamma1 + gamma2, eps3 = 2 eps1 + eps2; the Lap-groups vanish iff the y-identity holds up to the
kernel of Lap on functions of y.)  Here g_r are the row functions (x = y/4) and f_X the Totals, both in units
kappa_tilde^2-free H^4/(4 pi)^4 (the common factor drops out).

The left-hand sides are built from printed_inputs.TOTALS directly (not from derived.py).  The right-hand
sides are tested for: (i) the rows derived with (114) recomposed from (106)+(113); (ii) the printed Table IV;
(iii) the rows derived with the printed (114); (iv) the rows derived with the 'flipped' (114).
Expected: all five residuals vanish for (i) only; for (ii) and (iv) the (aa')^3 and (aa')^2(a^2+a'^2)
residuals are nonzero and the Lap groups vanish; (iii) also fails.  Runtime: about 3 s.
"""
import sympy as sp
import printed_inputs as PI
import printed_targets as PT
import derived as DV

y = PI.y
x = DV.x
D = PI.D
UNIT = DV.UNIT


def L(f):
    return sp.expand((4*y - y**2)*sp.diff(f, y, 2) + 4*(2 - y)*sp.diff(f, y))


def Ln(f, n):
    for _ in range(n):
        f = L(f)
    return f


def fX(X):
    """D = 4 Total of operator X, units H^4/(4 pi)^4, as a function of y."""
    t = PI.TOTALS[X]
    val = 0
    for k, p in (('p0', 4), ('p1', 3), ('p2', 2)):
        if t[k] != 0:
            val += sp.nsimplify(sp.simplify((t[k]/UNIT).subs(D, 4)))*y**(-p)
    if t['inv'] != 0:
        val += sp.nsimplify(sp.simplify(t['inv']/UNIT))/y
    return sp.expand(val)


f = {X: fX(X) for X in DV.ORDER_X}
LHS = {
    'p3': Ln(f['alpha'], 2) + L(f['beta1']) + f['gamma1'] + 2*f['gamma3'],
    'p2s': L(f['beta2']) + f['gamma2'] + f['gamma3'],
    'p2Lap': f['eps1'] + 2*f['eps3'],
    'p1sLap': L(f['delta']) + f['eps2'] + f['eps3'],
    'p1Lap2': f['zeta'],
}


def rhs(rows):
    G = {k: sp.expand(rows.get(k, 0)).subs(x, y/4) for k in PT.ROW_ORDER}
    return {
        'p3': Ln(G[('p3', 3, 0)], 3) + Ln(G[('p3', 2, 0)], 2) + L(G[('p3', 1, 0)]) + G[('p3', 0, 0)],
        'p2s': Ln(G[('p2s', 3, 0)], 3) + Ln(G[('p2s', 2, 0)], 2) + L(G[('p2s', 1, 0)]) + G[('p2s', 0, 0)],
        'p2Lap': G[('p2', 0, 1)] + L(G[('p2', 1, 1)]),
        'p1sLap': G[('p1s', 0, 1)] + L(G[('p1s', 1, 1)]),
        'p1Lap2': G[('p1', 0, 2)],
    }


versions = {
    '(i)   derived, (114) recomposed': DV.assemble(version='recomposed')[0],
    '(ii)  printed Table IV': PT.TABLE_IV,
    '(iii) derived, printed (114)': DV.assemble(version='printed')[0],
    '(iv)  derived, flipped (114)': DV.assemble(version='flipped')[0],
}
print('== Exact D = 4 pointwise identities, LHS from the printed Totals; residual = LHS - RHS ==')
for name, rows in versions.items():
    r = rhs(rows)
    print(f'-- {name}')
    for grp in LHS:
        res = sp.simplify(LHS[grp] - r[grp])
        print(f'     {grp:7s}: {res}')
