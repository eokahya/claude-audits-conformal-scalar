"""derived.py -- T21: our own reduction of the 3rd-6th terms of (B 104) to the eleven operators.

Purpose
    Implements the coefficient functions DERIVED in notes/chapters/T21.tex (Sec. "Derivation")
    for the two structures (H = 1, G = (aa')^m F, m = D/2 - 1, X = A or C):
        T34[X] = d_0[d_0 G Lap' X] + d'_0[d'_0 G Lap X]           (3rd + 4th terms of (104))
        T56[X] = d_0[d_0 G d'_0^2 X] + d'_0[d'_0 G d_0^2 X]       (5th + 6th terms of (104))
    as  T[X] = Sum_op op[f_op](y),  op in (B 90)-(B 100).
    With (B 104):  -iM^2 |_{3-6} = kappa~^2 { -C2 T34[A] + C3 T34[C] + C4 T56[A] - C4 T56[C] }.

    assemble(inputs) recomputes the targets (derived rows and header coefficients of every
    Table XXI-XXXI) from an inputs dictionary shaped like printed_inputs.INPUTS, so that a
    later correction of an input (e.g. of C2..C4, of the signs in (104), of the coefficients of
    (74) or (86)) propagates automatically.

Building blocks (all derived in the notes; checked in check_identities.py):
    K1 = I[F'X'],  K2 = I^2[F'X''],  L = I[F'X''],  J2 = I^2[F X''],  J3 = I^3[F X'''],
    N1 = I[F X''],  Z = Box X = (4y - y^2) X'' + D (2 - y) X'.

Expected result: check_pointwise.py finds these rows equal to the brute-force T34, T56 exactly.
"""
import sympy as sp
from t21lib import Iop as I, dy, Y as y, D as Dsym, boxhat_ps as boxhat, OPNAMES, PS
import printed_inputs as PI

R = sp.Rational


def _blocks(F, X, DD):
    return dict(K1=I(dy(F) * dy(X)), K2=I(dy(F) * dy(X, 2), 2), L=I(dy(F) * dy(X, 2)),
                J2=I(F * dy(X, 2), 2), J3=I(F * dy(X, 3), 3), N1=I(F * dy(X, 2)))


def rows_T34(F, X, DD=Dsym, c86=None, c74=None):
    """Coefficient functions f_op of T34[X]  (dict op -> expression in y)."""
    m = DD / 2 - 1
    c86 = 2 * (DD - 1) if c86 is None else c86            # (86): f Lap A = Lap I^2[fA''] + c86 aa' I[f'A']
    fy, faa, flapI = (1, DD - 1, -R(1, 2)) if c74 is None else c74   # (74)
    b = _blocks(F, X, DD)
    K1, K2, L, J2, J3 = b['K1'], b['K2'], b['L'], b['J2'], b['J3']
    u1 = 2 * (DD - 1) * (K1 + K2) + 2 * (DD + 3) * (y - 2) * L
    u2 = 4 * (DD + 1) * L
    u3 = 8 * L
    h3 = (m + 3) * u3 + (y - 2) * dy(u3)
    f = {k: PS() for k in OPNAMES}
    # 4-derivative block: Lap d_0^2[(aa')^m (J2-J3)] + mirror
    f['delta'] += -(J2 - J3)
    f['zeta'] += 2 * (J2 - J3)
    f['eps2'] += m * (m + 1) * (J2 - J3)
    # c86 (aa')^{m+1} K1 block:  d_0^2[(aa')^{m+1} K1] + mirror
    f['beta2'] += -c86 * K1
    f['eps1'] += 2 * c86 * K1
    f['gamma2'] += c86 * (m + 1) * (m + 2) * K1
    #   2 c86 (aa')^{m+1}(a d_0 + a' d'_0) K1 /2 via (74)
    f['gamma3'] += c86 * 2 * fy * y * dy(K1)
    f['gamma1'] += c86 * 2 * faa * K1
    f['eps1'] += c86 * 2 * flapI * I(K1)
    # m Lap d_0[a (aa')^m J3] + mirror
    f['eps2'] += m * (m + 1) * J3
    f['eps3'] += m * fy * y * dy(J3)
    f['eps1'] += m * faa * J3
    f['zeta'] += m * flapI * I(J3)
    # -d_0[(aa')^m U] - mirror, U = a^2 a' u1 + a a'^2 u2 + a^3 u3
    f['gamma2'] += -((m + 2) * u1 + (y - 2) * dy(u1) + 2 * dy(u2) + 2 * dy(u3))
    f['gamma1'] += -(4 * dy(u1) + 2 * (m + 1) * u2 + 2 * (y - 2) * dy(u2))
    #   -(aa')^m (a^4 + a'^4) h3 = -1/4 eps2 I^2[h3] + gamma2[(y-2)h3 + (D-1)/2 I[h3]] + 2 gamma1 h3
    f['eps2'] += -R(1, 4) * I(h3, 2)
    f['gamma2'] += (y - 2) * h3 + R(1, 2) * (DD - 1) * I(h3)
    f['gamma1'] += 2 * h3
    return f


def rows_T56(F, X, DD=Dsym, c86=None, c74=None):
    """Coefficient functions f_op of T56[X] = T34[X] - S[Box X] - (D-2) M[X]."""
    m = DD / 2 - 1
    fy, faa, flapI = (1, DD - 1, -R(1, 2)) if c74 is None else c74
    f = rows_T34(F, X, DD, c86, c74)
    b = _blocks(F, X, DD)
    K1, N1 = b['K1'], b['N1']
    Z = boxhat(X, DD)
    v1, v2 = (y - 2) * F * dy(Z), 2 * F * dy(Z)
    # -S[Z]
    f['beta1'] += 2 * F * Z
    f['eps2'] += -F * Z + R(1, 2) * I(v2)
    f['gamma1'] += -2 * m * (m + 1) * F * Z + 2 * ((m + 1) * v1 + (y - 2) * dy(v1)) - 4 * dy(v2)
    f['gamma2'] += (2 * dy(v1) + m * v2 + (y - 2) * dy(v2)) - 2 * ((y - 2) * dy(v2) + R(1, 2) * (DD - 1) * v2)
    # M[X] = P1 + P2 + P3 + P4 (+ mirrors)
    M = {k: PS() for k in OPNAMES}
    M['beta1'] += -2 * (y - 2) * K1                      # P1
    M['eps2'] += (y - 2) * K1
    M['gamma1'] += 2 * m * (m + 1) * (y - 2) * K1
    M['beta2'] += -2 * K1                                # P2
    M['eps1'] += 4 * K1 + 4 * flapI * I(K1)
    M['gamma3'] += 4 * fy * y * dy(K1)
    M['gamma1'] += 4 * faa * K1
    M['gamma2'] += 2 * (m + 1) * (m + 2) * K1
    n1, n2 = (y - 2) * N1, 2 * N1                        # P3
    M['gamma1'] += m * (2 * (m + 1) * n1 + 2 * (y - 2) * dy(n1) + 4 * dy(n2))
    M['gamma2'] += m * (2 * dy(n1) + (m + 2) * n2 + (y - 2) * dy(n2))
    k1, k2 = (y - 2) * K1, 2 * K1                        # P4
    M['gamma1'] += -(2 * (m + 1) * k1 + 2 * (y - 2) * dy(k1) + 4 * dy(k2)) + 4 * dy(k2)
    M['gamma2'] += (-(2 * dy(k1) + 2 * (m + 1) * k2 + 2 * (y - 2) * dy(k2))
                    + 2 * ((y - 2) * dy(k2) + R(1, 2) * (DD - 1) * k2))
    M['eps2'] += -R(1, 2) * I(k2)
    for k in OPNAMES:
        f[k] += -2 * m * M[k]
    return f


def assemble(inputs=None, F=None, A=None, Cf=None, DD=Dsym, convention=+1):
    """Recompute the T21 targets from an inputs dictionary.

    inputs      dict shaped like printed_inputs.INPUTS (uses 'C105', 'c104', 'id74', 'id86');
                defaults to the printed values.
    F, A, Cf    PS power sums in y; defaults: generic powers y^p, y^q, y^s (symbols p, q, s).
    convention  +1: tables defined by -iM^2 = +kappa~^2 Sum op f (the convention under which our
                reduction is written); -1: by -iM^2 = -kappa~^2 Sum op f as printed in (B 130).
    Returns dict with
        'headers'[op][label]  derived header coefficient = the (104) coefficient of that label
                              (only for the operators that actually occur in that label)
        'rows'[op][label]     derived row: coefficient function such that
                              convention * kappa~^2 * header * op[row] is the contribution of
                              that label to -iM^2 (so rows flip sign with the convention).
    """
    if inputs is None:
        inputs = PI.INPUTS
    C = inputs['C105']['expr']
    c104 = inputs['c104']['expr']
    c74 = inputs.get('id74', {}).get('expr')
    c74 = None if c74 is None else (c74['fy'], c74['faa'], c74['lapI'])
    c86 = inputs.get('id86', {}).get('expr', {}).get('c')
    if F is None:
        p, q, s = sp.symbols('p q s')
        F, A, Cf = PS({p: 1}), PS({q: 1}), PS({s: 1})
    rA34, rC34 = rows_T34(F, A, DD, c86, c74), rows_T34(F, Cf, DD, c86, c74)
    rA56, rC56 = rows_T56(F, A, DD, c86, c74), rows_T56(F, Cf, DD, c86, c74)
    src = {'3A': rA34, '3C': rC34, '4A': rA56, '4C': rC56}
    headers, rows = {}, {}
    for op in OPNAMES:
        headers[op], rows[op] = {}, {}
        for lab in ('3A', '3C', '4A', '4C'):
            if src[lab][op].is_zero():
                continue
            headers[op][lab] = c104[lab]
            rows[op][lab] = (src[lab][op] * convention).simplify()
    return {'headers': headers, 'rows': rows, 'C': C}


def rows_closed(F, X, DD=Dsym):
    """The same rows in the simplified closed form printed in the notes (eqs. T21:R34, T21:R56).

    Returns (f34, f56).  check_derived.py verifies f34 == rows_T34 and f56 == rows_T56 identically.
    """
    Fp, Xp, Xpp, Xppp = dy(F), dy(X), dy(X, 2), dy(X, 3)
    K1, K2, L = I(Fp * Xp), I(Fp * Xpp, 2), I(Fp * Xpp)
    K3 = I(Fp * Xpp, 3)
    J2, J3, N1 = I(F * Xpp, 2), I(F * Xppp, 3), I(F * Xpp)
    Z = boxhat(X, DD)
    w = Fp * Xpp
    f34 = {k: PS() for k in OPNAMES}
    f34['beta2'] = -2 * (DD - 1) * K1
    f34['gamma1'] = (4 * (DD - 1)**2 * K1 - 8 * (DD - 1) * Fp * Xp - 4 * (DD - 1) * (DD + 4) * L
                     - 16 * (DD + 1) * (y - 2) * w)
    f34['gamma2'] = (R(1, 2) * (DD - 2) * (DD - 1) * (DD + 2) * K1 + (DD - 1) * (DD + 2) * K2
                     - (DD - 1) * (DD + 2) * (y - 2) * L - 2 * (DD - 1) * (y - 2) * Fp * Xp
                     - 2 * (DD - 1) * (y - 2)**2 * w - 8 * (DD + 3) * w)
    f34['gamma3'] = 4 * (DD - 1) * y * Fp * Xp
    f34['delta'] = J3 - J2
    f34['eps1'] = 4 * (DD - 1) * K1 - 2 * (DD - 1) * I(K1) + R(1, 2) * (DD - 1) * (DD - 2) * J3
    f34['eps2'] = R(1, 4) * DD * (DD - 2) * J2 - DD * K3 - 2 * (y - 2) * K2
    f34['eps3'] = R(1, 2) * (DD - 2) * y * I(F * Xppp, 2)
    f34['zeta'] = 2 * (J2 - J3) - R(1, 4) * (DD - 2) * I(J3)
    f56 = {k: v for k, v in f34.items()}
    f56['beta1'] = 2 * F * Z + 2 * (DD - 2) * (y - 2) * K1
    f56['beta2'] = -2 * K1
    f56['gamma1'] = (f34['gamma1'] - R(1, 2) * DD * (DD - 2) * F * Z + (DD + 2) * (y - 2) * F * dy(Z)
                     + 2 * y * (y - 4) * dy(F * dy(Z))
                     - (DD - 2) * (R(1, 2) * (DD**2 - 4 * DD - 4) * (y - 2) * K1 + 4 * (DD - 1) * K1
                                   + R(1, 2) * (DD - 2) * (DD + 2) * (y - 2) * N1
                                   + (DD - 2) * (y**2 - 4 * y + 8) * F * Xpp - 2 * (y - 2)**2 * Fp * Xp))
    f56['gamma2'] = (f34['gamma2'] - (DD - 2) * F * dy(Z)
                     - (DD - 2) * (R(1, 2) * (DD + 4) * (DD - 2) * (K1 + N1) + 2 * (DD - 2) * (y - 2) * F * Xpp
                                   - 2 * (y - 2) * Fp * Xp))
    f56['gamma3'] = 4 * y * Fp * Xp
    f56['eps1'] = f34['eps1'] - (DD - 2) * (4 * K1 - 2 * I(K1))
    f56['eps2'] = f34['eps2'] - F * Z + I(F * dy(Z)) - (DD - 2) * ((y - 2) * K1 - I(K1))
    return f34, f56


def corrected_outputs():
    """Sequential-pass hand-off of T21 (machine-readable summary; strings + sympy objects).

    rows:        rows_closed(F, X) (the derived rows of label 3 = T34[X], label 4 = T56[X]);
    headers:     -C2 f(3A) + C3 f(3C) + C4 f(4A) - C4 f(4C) in every table (from (B 104));
    prefactor:   -iM~^2_3ptcross(normal) = +kappa kappa~ Sum_op op[f_op]  (T18-1, T20-1);
    completion:  correction.py gives the localizable completion of the printed (3A)/(4A) rows;
    delta:       check_delta.py: under reading R the rows carry T18's hidden delta exactly.
    """
    p, q = sp.symbols('p q')
    F, X = PS({p: 1}), PS({q: 1})
    f34, f56 = rows_closed(F, X)
    C = PI.CORRECTED_INPUTS['C105']['expr']
    return {
        'prefactor': 'kappa*kappa_t = (D-2) kappa^2/(8(D-1)), sign +',
        'headers': {'3A': -C['C2'], '3C': C['C3'], '4A': C['C4'], '4C': -C['C4']},
        'rows_label3_generic_powers': {k: v.expr() for k, v in f34.items() if not v.is_zero()},
        'rows_label4_generic_powers': {k: v.expr() for k, v in f56.items() if not v.is_zero()},
        'C_rows': 'A rows with A -> C',
        'printed_sets': 'rows (3A),(3C),(4A),(4C) of Tables XXI-XXXI fail pointwise (T21-1, T21-2); '
                        'no coefficient-only repair of (3A); (4A) repair needs >= 4 atoms (check_freefit.py)',
        'typos_T21_3': ['XXVIII header +C2 f_eps1(3A) -> -C2', 'XXX header: add +C4 f_eps3(4A)',
                        'XXXI header label f_delta(4A) -> f_zeta(4A)',
                        'XXXI rows (4A),(4C): I^3[FX^(2)] -> I^3[FX^(3)]', 'XXVIII row (4C): A\'\' -> C\'\''],
        'leading_Total_shift_indicative_unit_U': {'XXIV (1/y)^D': '(D-2)^2 (D^2+3D-24)/4',
                                                  'XXV (1/y)^D': '(D-2)^2 (D^2-5D+24)/8'},
        'hidden_delta_kink_convention': {'terms3+4': '-iM^2 > -i kappa kappa~ X delta, X/P = '
                                         '-8(D-1)(D^2-2D+2)/(D(D-2))',
                                         'terms5+6': 'X/P = -8(D-1)/(D-2)  (P = k H^2 a^2)'},
    }


if __name__ == '__main__':
    out = assemble()
    for op in OPNAMES:
        print(op, 'headers:', out['headers'][op])
    out2 = assemble(PI.CORRECTED_INPUTS)
    same = all((out['rows'][op][l] - out2['rows'][op][l]).is_zero()
               for op in OPNAMES for l in out['rows'][op])
    print('assemble(CORRECTED_INPUTS) rows == assemble(INPUTS) rows:', same)
    co = corrected_outputs()
    print('corrected_outputs keys:', list(co))
