"""derived.py -- T16 derived coefficient functions of the kinetic normal part (Paper B, Tables XI-XX).

Purpose   Encode the reduction derived by hand in notes/chapters/T16.tex (Sec. "Derivation"): every term
          of B (62) (normal part) written as  sum_X X[f_X(y)]  with the external operators (90)-(100),
          and assemble the rows f_X(A), f_X(B), f_X(C) of Tables XI-XX from an inputs dictionary, so that
          corrections of the inputs (coefficients of (62), C_A, C_C) can be propagated.
Method    The unit brackets U_k (term k of (62) = c_k * U_k) are built from the hand-derived building
          blocks
             H2dd(g)  = H^2 d_0 d'_0[(aa')^{D/2} g]      via (83) with n = D/2,
             Lapdd(g) = Lap d_0 d'_0[(aa')^{D/2-1} g]    via (83) with n = D/2-1,
             Quart(G) = (d_0 d'_0)^2 [(aa')^{D/2-1} G]   via the rescaled-frame identity
                        d^2[a^{D/2-1} f] = a^{D/2+1}(Box - D(D-2)H^2/4) f   (identity (Q) of the notes),
             S(f)     = H^2 d_0 d'_0[(aa')^{D/2-1}(a^2+a'^2) f]   (identity (S) of the notes),
          the same-point/mixed extraction identities (85)-(89) and (73)-(74).
          Coefficient functions are evaluated with powcalc (A, B, C, F powers, I without constants).
          assemble(inputs) returns  {'units': {k: {op: f}}, 'total': {op: f}, 'rows': ...}.
Expected  `python3 derived.py` prints the derived rows symbolically for A = Y**q, F = Y**(1-D/2)
          (as power sums) and the list of operators used per term.  Correctness of every unit is
          tested against brute force in check_canonical.py and check_pointwise.py.
Runtime   ~ 2 s.
"""
import sympy as sp
from powcalc import PS, Y, d, I
from opmaps import Bop, add

D = sp.Symbol('D')
n0 = D / 2 - 1
m2 = D * (D - 2) / 4          # mu^2 / H^2 of the CC scalar


# ----------------------------------------------------------------- building blocks (hand-derived)
def H2dd(g):
    """H^2 d_0 d'_0[(aa')^{D/2} g]  =  (83) with n = D/2 (m = 1, c_n = (D-2)^2/4), times H^2."""
    return {'gamma3': (d(g) * ((D - 1) * Y) + d(g, 2) * Y**2) * sp.Rational(1, 2),
            'beta2': g * sp.Rational(1, 2),
            'gamma2': d(g) * Y * sp.Rational(1, 2),
            'gamma1': g * ((D - 2)**2 / 4),
            'eps1': I(g) * sp.Rational(1, 2) - g}


def Lapdd(g):
    """Lap d_0 d'_0[(aa')^{D/2-1} g]  =  Lap applied to (83) with n = D/2-1 (m = 0, c_n = n0^2)."""
    return {'eps3': (d(g) * ((D - 1) * Y) + d(g, 2) * Y**2) * sp.Rational(1, 2),
            'delta': g * sp.Rational(1, 2),
            'eps2': d(g) * Y * sp.Rational(1, 2),
            'eps1': g * n0**2,
            'zeta': -g}


def Quart(G, keep_beta1=False):
    """(d_0 d'_0)^2[(aa')^{D/2-1} G] = alpha G - 2 m2 beta1 G + m2^2 gamma1 G - delta G + m2 eps2 G + zeta G.
    beta1 G = gamma1[Box G / H^2] is converted unless keep_beta1."""
    out = {'alpha': G, 'gamma1': G * m2**2, 'delta': -G, 'eps2': G * m2, 'zeta': G}
    if keep_beta1:
        out['beta1'] = G * (-2 * m2)
    else:
        out['gamma1'] = out['gamma1'] + Bop(G) * (-2 * m2)
    return out


def S2(K):
    """2 H^2 d_0 d'_0[(aa')^{D/2-1}(a^2+a'^2) K], hand-simplified form (notes, step (2c-ii))."""
    K1, K2 = d(K), d(K, 2)
    g2 = (K * (2 * n0 * (n0 + 2)) + K1 * (2 * (D + 1) * (Y - 2)) + K2 * (2 * (Y**2 - 4 * Y + 8))
          - (K1 * ((4 * Y - 8) * (D + 4)) + K2 * ((4 * Y - 8) * (2 * Y - 4))) * sp.Rational(1, 2)
          - (K * (2 * (D - 1) * (D + 2)) + K1 * (2 * (D - 1) * (2 * Y - 4))) * sp.Rational(1, 2))
    return {'gamma2': g2, 'gamma1': K1 * (-16), 'eps2': (I(K) * D + K * (2 * Y - 4)) * sp.Rational(1, 2)}


# ----------------------------------------------------------------- unit brackets
def U1(P, F):
    """d_i d'_i[P d_j d'_j iDcf] = zeta I^2[PF''] + 2(D-1) eps1 I[P'F']    (cf. (101))."""
    return {'zeta': I(P * d(F, 2), 2), 'eps1': I(d(P) * d(F)) * (2 * (D - 1))}


def U2(P, F):
    """d_0 d'_0[P d_0 d'_0 iDcf]  (the bracket of terms 2 and 9), steps (2a)-(2c) of the notes.
    (2c) uses the prior-verified same-point identity KW07 (I.75) = A (70):
        P d_0 d'_0 F = d_0 d'_0 G + (1/2) Lap I^2[K] + H^2 aa' {(2-y) K - (D-1) I[K]},
    G = I^2[P F''], K = I[P' F'], and then
        d_0 d'_0[(aa')^{D/2-1} d_0 d'_0 G] = Quart(G) + (n0 D/2) H2dd(G) - (n0/2) Lapdd(I[G])   (identity (R))."""
    G = I(P * d(F, 2), 2)
    K = I(d(P) * d(F))
    parts = [
        (H2dd(P * F), -n0 * D / 2),                    # (2a) + first half of (2b)
        (Lapdd(I(P * d(F), 2)), n0 / 2),               # (2b): A Lap I[F] -> Lap I^2[AF'] ...
        (H2dd(I(d(P) * F)), n0 * (D - 1)),             #       ... + 2(D-1)H^2 aa' I[A'F]
        (Lapdd(I(K, 2)), sp.Rational(1, 2)),           # (2c): (1/2) Lap I^2[K] piece
        (H2dd(K * (2 - Y) - I(K) * (D - 1)), 1),       # (2c): H^2 aa'{(2-y)K - (D-1)I[K]} piece
        (Quart(G), 1),                                 # (2c): d_0 d'_0[(aa')^{n0} d_0 d'_0 G]
        (H2dd(G), n0 * D / 2),
        (Lapdd(I(G)), -n0 / 2),
    ]
    return add(*[p for p, c in parts], coeffs=[c for p, c in parts])


def U2_alt(P, F):
    """Alternative route for (2c) via (85)_{00} and identity (S) (cross-check only)."""
    G = I(P * d(F, 2), 2)
    K = I(d(P) * d(F))
    parts = [(H2dd(P * F), -n0 * D / 2), (Lapdd(I(P * d(F), 2)), n0 / 2), (H2dd(I(d(P) * F)), n0 * (D - 1)),
             (Quart(G), 1), (H2dd(G), n0 * D / 2), (Lapdd(I(G)), -n0 / 2), (H2dd(K * (Y - 2)), 1), (S2(K), 1)]
    return add(*[p for p, c in parts], coeffs=[c for p, c in parts])


def U34(P, F):
    """d_i d'_0[P d_i d'_0 iDcf] + d_0 d'_i[P d_0 d'_i iDcf]  (bracket of terms 3 + 4, each with -1)."""
    G = I(P * d(F, 2), 2)
    W = I(P * d(F)) * n0 + I(d(P) * d(F), 2)
    return {'eps2': W * (D / 2),
            'eps3': d(W) * Y - d(G) * Y * n0,
            'eps1': W * (D - 1) - G * (n0 * (D - 1)),
            'zeta': I(W) * sp.Rational(-1, 2) + I(G) * (n0 / 2) + G * 2,
            'delta': -G}


def U5(P, F):
    """d_0 d'_0[P d_i d'_i iDcf]  (term 5), cf. (102)."""
    G = I(P * d(F, 2), 2)
    K = I(d(P) * d(F))
    return add(Lapdd(G), H2dd(K), coeffs=[-1, -2 * (D - 1)])


def U67(P, F):
    """d_i d'_0[P d_0 d'_i iDcf] + d_0 d'_i[P d_i d'_0 iDcf]  (terms 6 + 7)."""
    G = I(P * d(F, 2), 2)
    W = I(P * d(F)) * n0 + I(d(P) * d(F), 2)
    return {'eps1': W - G * (n0 * (D - 1)),
            'zeta': I(W) * sp.Rational(-1, 2) + G * 2 + I(G) * (n0 / 2),
            'eps3': -(d(G) * ((D - 1) * Y) + d(G, 2) * Y**2),
            'delta': -G,
            'eps2': -(d(G) * Y)}


def U8(P, F):
    """d_i d'_i[P d_0 d'_0 iDcf]  (term 8)."""
    G = I(P * d(F, 2), 2)
    K = I(d(P) * d(F))
    return {'eps3': (P * d(F) * ((D - 1) * Y) + P * d(F, 2) * Y**2) * sp.Rational(-1, 2),
            'eps2': (P * d(F) * Y + P * Bop(F)) * sp.Rational(-1, 2),
            'eps1': P * F * (-n0**2) + K * (2 * (D - 1)),
            'zeta': G}


UNITS = {1: U1, 2: U2, 34: U34, 5: U5, 67: U67, 8: U8, 9: U2}


def default_inputs():
    """Printed inputs: coefficients of the nine terms of B (62) and C_A, C_C of B (63)."""
    CA = (D - 1) / (D - 3)
    CC = 2 * (D - 2) / (D - 3)
    return {'CA': CA, 'CC': CC,
            'c62': {1: -1, 2: 'CA', 3: -1, 4: -1, 5: 1, 6: 1, 7: 1, 8: 1, 9: '-CC'}}


def _coef(c, inp):
    if c == 'CA':
        return inp['CA']
    if c == '-CC':
        return -inp['CC']
    if c == 'CC':
        return inp['CC']
    return sp.sympify(c)


def assemble(inputs=None, A=None, B=None, C=None, F=None):
    """Recompute all derived targets from an inputs dictionary.
    A, B, C, F: power sums (defaults: A = Y**qA, B = Y**qB, C = Y**qC, F = Y**(1-D/2)).
    Returns dict with
       'units'   : {k: {op: PS}}       unit brackets (k = 1, 2, 34, 5, 67, 8, 9)
       'coef'    : {k: coefficient in (62)}  (34 and 67 require c3 = c4, c6 = c7)
       'rows'    : {op: {'A_CA': ..., 'A_unit': ..., 'B': ..., 'C': ...}}  in the layout of the tables:
                   f_X = C_A f_X(A)|_{C_A part} + f_X(A)|_{unit part} + f_X(B) + C_C f_X(C) * sign
       'total'   : {op: PS}  = sum_k c_k U_k  (the full bracket of (62): -iM^2 = kappa^2 * sum_X X[total_X])
    """
    inp = inputs or default_inputs()
    qA, qB, qC = sp.symbols('qA qB qC')
    A = A or PS.mono(qA); B = B or PS.mono(qB); C = C or PS.mono(qC)
    F = F or PS.mono(1 - D / 2)
    c = {k: _coef(v, inp) for k, v in inp['c62'].items()}
    assert sp.simplify(c[3] - c[4]) == 0 and sp.simplify(c[6] - c[7]) == 0
    units = {1: U1(A, F), 2: U2(A, F), 34: U34(A, F), 5: U5(B, F), 67: U67(B, F), 8: U8(B, F), 9: U2(C, F)}
    coef = {1: c[1], 2: c[2], 34: c[3], 5: c[5], 67: c[6], 8: c[8], 9: c[9]}
    total = add(*[units[k] for k in units], coeffs=[coef[k] for k in units])
    rows = {}
    for op in set().union(*[set(u) for u in units.values()]):
        z = PS()
        rows[op] = {'A_CA': units[2].get(op, z) * (c[2] / inp['CA']),
                    'A_unit': units[1].get(op, z) * c[1] + units[34].get(op, z) * c[3],
                    'B': units[5].get(op, z) * c[5] + units[67].get(op, z) * c[6] + units[8].get(op, z) * c[8],
                    'C': units[9].get(op, z) * (c[9] / inp['CC'])}
    return {'units': units, 'coef': coef, 'total': total, 'rows': rows, 'inputs': inp}


# ----------------------------------------------------------------- sequential pass
# Ledger check: no ledger entry changes an input of T16 (coefficients of (62), C_A, C_C of (63) are
# confirmed by T14), so CORRECTED_INPUTS = default_inputs().
CORRECTED_INPUTS = None   # -> default_inputs()


def delta_local_addition():
    """Non-log local term to ADD to kappa^2 sum_X X[f_X] (reading R: f_X functions of y computed pointwise,
    external operators acting as distributions) so that the sum equals the full kinetic 3-pt part
    (normal + inner delta of B (60)) for the constant coincident propagator parts
    A_c = -k Pc, B_c = -k/(D-2), C_c = k/((D-2)(D-3)), Pc = pi cot(pi D/2)  [T16 notes, Step 12;
    check_delta_content.py].  Returned in units i kappa^2 k, as coefficients of H^2 a^2 delta and Lap delta."""
    Pc = sp.Symbol('Pc')
    CA = (D - 1) / (D - 3)
    X = CA * Pc + 2 / (D - 3)**2
    m = D * (D - 2) / 4
    return {'H2a2': sp.simplify(2 * m * X), 'Lap': 1 / (D - 2), 'X': X}


def corrected_outputs():
    """Final T16 results for later tasks."""
    res = assemble(CORRECTED_INPUTS)
    return {
        'overall': '-iM^2_3ptK(normal) = +kappa^2 sum_X X[f_X]; headers f_X = C_A f(A) + f(A)|unit + f(B) - C_C f(C)',
        'rows': res['rows'],            # derived rows (A = y^qA, B = y^qB, C = y^qC, F = y^(1-D/2)) as power sums
        'units': res['units'],
        'delta_local_addition_units_i_kappa2_k': delta_local_addition(),
        'printed_term2_mechanism': 'printed = U_2 - R - Qm + identified slips (diag_term2.py)',
    }


if __name__ == '__main__':
    res = assemble()
    print('derived.py: coefficients of the unit brackets in (62):', res['coef'])
    for k, u in res['units'].items():
        print(f'  unit {k}: operators', sorted(op for op, g in u.items() if not g.is_zero()))
    print('Header convention implied by (62): f_X = C_A f_X(A) + [unit-coefficient A terms] + f_X(B) - C_C f_X(C)')
    print('  C-row multiplier (c_9 / C_C) =', sp.simplify(res['coef'][9] / res['inputs']['CC']))
    print('  overall: -iM^2_3ptK(normal) = +kappa^2 * sum_X X[f_X]   (printed (103): -kappa^2)')
    dl = delta_local_addition()
    print('Sequential pass: local addition (units i kappa^2 k) to sum_X X[f_X] under reading R:')
    print('  H^2 a^2 delta coefficient 2 m X =', dl['H2a2'], ';  Lap delta coefficient =', dl['Lap'], ';  X =', dl['X'])
    e = sp.Symbol('e')
    Pc_ser = 2 / e - sp.pi**2 * e / 6
    print('  at D = 4 + e:  2 m X =', sp.series(dl['H2a2'].subs(sp.Symbol('Pc'), Pc_ser).subs(D, 4 + e), e, 0, 1).removeO())
