"""
printed_inputs.py -- printed inputs used by task T06 (Paper A, Table VI), as SymPy objects.

Every object carries its source.  Paper A = arXiv:1409.7753v2 (Boran, Kahya, Park).
KW07 = Kahya & Woodard, Phys. Rev. D 76, 124005 (2007); the KW07 identities used here
were re-derived and verified in the prior audit
(repository eokahya/claude-audits-quantum-gravity, ch05, Task 12).

Table VI itself is a TARGET and is NOT in this file (see printed_targets.py).

Conventions used in all T06 scripts:  b == a' ,  m == a a' ,  n == a^2 + a'^2 ,
u == a a' H^2 ||Delta x||^2 ;  "box_fy" means Box f(y) / H^2 expressed through f', f''.
"""
import sympy as sp

D, H = sp.symbols('D H', positive=True)
Y = sp.Symbol('y', positive=True)

INPUTS = {
    # (33) y = a a' H^2 { ||Delta x||^2 - (eta - eta')^2 }   (i delta dropped: pointwise identities)
    'eq33_y': {'source': 'Paper A Eq. (33) [= KW07 (I.11)]',
               'value': 'a*ap*H**2*(r2 - (eta-etap)**2), a=-1/(H eta)'},
    # (61) d'_i = -d_i , grad'^2 = grad^2 on functions of Delta x
    'eq61': {'source': 'Paper A Eq. (61)', 'value': "d'_i -> -d_i, Lap' -> Lap"},
    # (62) Box = -a^-2 d0^2 - (D-2) H a^-1 d0 + a^-2 Lap ; c62 = coefficient (D-2)
    'c62': {'source': 'Paper A Eq. (62)', 'value': D - 2},
    # Box f(y) / H^2 = c2(y) f'' + c1(y) f'  [KW07 (I.93); pointwise part of Paper A (105)]
    'box_fy': {'source': 'KW07 (I.93) (prior-verified); Paper A (105) pointwise part',
               'value': (4*Y - Y**2, D*(2 - Y))},
    # (I.84): (d0 + d0') f = H (a+a') kappa84(y) f'(y),  kappa84 = y
    'I84': {'source': 'KW07 (I.84) (prior-verified)', 'value': Y},
    # (I.86): (a' d0 + a d0') f = c_f H a a' f + c_lap Lap I[f] / H
    'I86': {'source': 'KW07 (I.86) (prior-verified)', 'value': (-(D - 1), sp.Rational(1, 2))},
    # (I.88): (a d0 + a' d0') f = H (a+a')^2 y f' + c_f H a a' f + c_lap Lap I[f] / H
    'I88': {'source': 'KW07 (I.88) (prior-verified)', 'value': (D - 1, -sp.Rational(1, 2))},
    # (79): u f = c_I I[f] + c_lap Lap I^2[f] / (a a' H^2)   [-grad.grad' = +Lap on f(Delta x)]
    'eq79': {'source': 'Paper A Eq. (79) [= KW07 (I.74)], with (61)',
             'value': (-(D - 1) / 2, sp.Rational(1, 4))},
    # (74) all indices temporal: weights of the y-derivative structures
    #   main: d0^2 d0'^2 I^4[F A'''']
    #   w4  * (d0^2 d0'^2 y) * J1,   J1 = I[F'A'] + I^2[F'A''] + I^3[F'A''']
    #   K2 = w2[0]*y0*y0''' + w2[1]*y0'*y00'' ... (see derived.py) multiplies J2 = I[F'A''] + I^2[F'A''']
    #   K3 multiplies J3 = I[F'A''']
    'eq74': {'source': 'Paper A Eq. (74) (rho=sigma=alpha=beta=0); symmetrization of unit weight',
             'value': {'w4': 1, 'w2': (2, 2, 1, 2), 'w3': (4, 1, 1),
                       'J1': (1, 1, 1), 'J2': (1, 1), 'J3': (1,)}},
    # (80)-(90) external operators: (prefactor polynomial in a, a', H ; derivative operator)
    'ops': {'source': 'Paper A Eqs. (80)-(90)',
            'value': {'alpha': ('m**2', 'Box^2'), 'beta1': ('m**2*H**2', 'Box'),
                      'beta2': ('m*n*H**2', 'Box'), 'gamma1': ('m**2*H**4', '1'),
                      'gamma2': ('m*n*H**4', '1'), 'gamma3': ('m*(a+b)**2*H**4', '1'),
                      'delta': ('n', 'Lap Box'), 'eps1': ('m*H**2', 'Lap'),
                      'eps2': ('n*H**2', 'Lap'), 'eps3': ('(a+b)**2*H**2', 'Lap'),
                      'zeta': ('1', 'Lap^2')}},
}

OPS = ['alpha', 'beta1', 'beta2', 'gamma1', 'gamma2', 'gamma3', 'delta', 'eps1', 'eps2', 'eps3', 'zeta']


# ---------------------------------------------------------------------------
# CORRECTED INPUTS (sequential pass).  The corrections ledger handed to T06
# (T01-T05, T09, T10, T13, T14, T15 entries) contains no entry that changes any input
# listed above: T05 confirmed (74), (79) and (80)-(90) as printed (T05-3/T05-4
# concern table captions only, T05-2 the label of Table V); T04-1 (factor 4) and
# T04-2 (C1c, C3c) act on the coefficients that MULTIPLY the Table VI functions
# (Tables IX-XIX, (91)), not on the identity itself; T15 concerns Paper B (69)-(72) and
# B Table I only.  Hence CORRECTED_INPUTS == INPUTS.
CORRECTIONS = {}
CORRECTED_INPUTS = dict(INPUTS)
CORRECTED_INPUTS.update(CORRECTIONS)


def corrected_inputs():
    """Plain dict {key: value} of the corrected inputs (sequential pass)."""
    return {k: v['value'] for k, v in CORRECTED_INPUTS.items()}


def default_inputs():
    """Plain dict {key: value} of the printed inputs."""
    return {k: v['value'] for k, v in INPUTS.items()}


if __name__ == '__main__':
    for k, v in INPUTS.items():
        print(f"{k:8s} [{v['source']}]\n         {v['value']}")
    print('\nSEQUENTIAL PASS: CORRECTIONS =', CORRECTIONS or 'none (no ledger entry changes a T06 input)')
