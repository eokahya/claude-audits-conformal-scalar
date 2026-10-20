"""printed_inputs.py -- the printed inputs of task T05 (Paper A, arXiv:1409.7753v2), as sympy objects.

Every entry carries its source.  INPUTS are the equations the derivation is
allowed to use; PRINTED_TARGETS are the printed values the derivation is
compared with (never used as inputs).  Placeholder symbols:
    J11 = I[F'A'],  J12 = I[F'A''],  J13 = I[F'A'''],
    J22 = I^2[F'A''], J23 = I^2[F'A'''], J33 = I^3[F'A'''],
    I4  = I^4[F A''''];   the same with C in place of A: J12c, J23c, J33c, I4c.
Operator symbols: alpha, beta1, beta2, gamma1, gamma2, gamma3, delta, eps1, eps2, eps3, zeta.

CORRECTED_INPUTS (sequential pass) = INPUTS with the ledger corrections T04-1
(overall factor -4 kappa~^2 instead of -kappa~^2) and T04-2 (C1c, C3c) applied.

Run `python3 printed_inputs.py` to print the table.
"""
import sympy as sp

D, H, a, ap, eta, deltaS = sp.symbols('D H a ap eta delta', real=True)
J11, J12, J13, J22, J23, J33, I4 = sp.symbols('J11 J12 J13 J22 J23 J33 I4')
J12c, J23c, J33c, I4c = sp.symbols('J12c J23c J33c I4c')
kappa_t = sp.Symbol('kappa_t', positive=True)     # kappa~ = (D-2) kappa / (8 (D-1))
Box, Lap = sp.symbols('Box Lap', commutative=True)   # symbolic operator placeholders
OPS = sp.symbols('alpha beta1 beta2 gamma1 gamma2 gamma3 delta eps1 eps2 eps3 zeta')

INPUTS = {
    'y': dict(src='A (33), p. 5',
              expr='y = a a\' H^2 [ |x - x\'|^2 - (|eta - eta\'| - i delta)^2 ],  a = -1/(H eta)',
              note='used without i*delta at spacelike separation (pointwise derivatives)'),
    'rules61': dict(src='A (61), p. 8', expr="d'_i = -d_i,  nabla'^2 = nabla^2,  d^2 = -d_0^2 + nabla^2"),
    'box62': dict(src='A (62), p. 8',
                  expr=-a**-2 * sp.Symbol('d0^2') - (D - 2) * H / a * sp.Symbol('d0') + a**-2 * Lap),
    'F63': dict(src='A (63), p. 8',
                expr=H**(D - 2) / (4 * sp.pi)**(D / 2) * sp.gamma(D / 2 - 1) * (4 / sp.Symbol('y'))**(D / 2 - 1),
                note='i Delta_cf = (a a\')^(D/2-1) F(y)'),
    'prefactor_66': dict(src='A (66), p. 9 (= A (26) times the scalar line)', expr=-kappa_t**2,
                         note='overall factor of the seven structures; (aa\')^(D/2-1) carried separately'),
    'C1a': dict(src='A (67), p. 9', expr=-4 * (D - 1) / (D - 3)),
    'C2a': dict(src='A (67), p. 9', expr=-2 * (D - 2) / (D - 3)),
    'C3a': dict(src='A (67), p. 9', expr=4 * (D - 2) / (D - 3)),
    'Cb': dict(src='A (67), p. 9', expr=sp.Integer(4)),
    'C1c': dict(src='A (67), p. 9', expr=2 * (D - 2)**2 / ((D - 3) * (D - 2))),
    'C2c': dict(src='A (67), p. 9', expr=2 / ((D - 3) * (D - 2))),
    'C3c': dict(src='A (67), p. 9', expr=(D - 1) / ((D - 3) * (D - 2))),
    'I68': dict(src='A (68) = KW07 (I.68)', expr='I[f](y) = int^y dy\' f(y\')'),
    'id69': dict(src='A (69) = KW07 (I.70)', expr="f{A'' y_rho y_sigma' + A' y_rho sigma'} = d_rho d'_sigma I^2[fA''] + y_rho sigma' I[f'A']"),
    'id70_73': dict(src='A (70)-(73) = KW07 (I.75)-(I.78)', expr='see check_reused_identities.py'),
    # (79): a a' H^2 |dx|^2 f = k79_1 I[f] + k79_2 (grad.grad')/(a a' H^2) I^2[f]
    'k79_1': dict(src='A (79) = KW07 (I.74)', expr=-(D - 1) / sp.Integer(2)),
    'k79_2': dict(src='A (79) = KW07 (I.74)', expr=-sp.Rational(1, 4)),
}

# Spatial derivatives of y, in units of H^2 a a' (A (76)); recomputed from (33) in derived.py.
PRINTED_TARGETS = {
    '76': dict(src='A (76), p. 10',
               expr={'dy_dxi': 2, 'dy_dxpj': -2, 'd2y_dxidxj': 2, 'd2y_dxidxpj': -2,
                     'trace_unprimed': 2 * (D - 1), 'trace_primed': 2 * (D - 1), 'third_fourth': 0},
               note='coefficients of H^2 a a\' Delta x_i, H^2 a a\' eta_ij, ...'),
    '77_line1_T2': dict(src='A (77) first line, p. 10', expr=(2 * (D - 1))**2 + 2 * 2**2 * (D - 1),
                        note='coefficient of (H^2 a a\')^2 {J12 + J22... } i.e. {I[F\'A\'\']+I^2[F\'A\'\'\']}'),
    '77_line2_T3': dict(src='A (77) second line, p. 10', expr=4 * 2**3 + 2**3 * (D - 1) + 2**3 * (D - 1),
                        note='coefficient of (H^2 a a\')^3 |dx|^2 I[F\'A\'\'\']'),
    '77_last_T2': dict(src='A (77) last line, p. 10', expr=8 * (D**2 - 1)),
    '77_last_T3': dict(src='A (77) last line, p. 10', expr=16 * (D + 1)),
    '78': dict(src='A (78), p. 10',
               expr={'zeta': I4, 'gamma1': 4 * (D**2 - 1) * (J12 - J23), 'eps1': 4 * (D + 1) * J33}),
    'TableV': dict(src='A Table V, p. 20 (row labels as printed)',
                   expr={'gamma1': 4 * (D**2 - 1) * (J12 - J23), 'eps1': 4 * (D + 1) * J33, 'delta': I4}),
    'TableXII_2a_2c': dict(src='A Table XII, p. 23',
                           expr={'2a': 4 * (D**2 - 1) * (J12 - J23), '2c': 4 * (D**2 - 1) * (J12c - J23c)}),
    'TableXVI_2a_2c': dict(src='A Table XVI, p. 25', expr={'2a': 4 * (D + 1) * J33, '2c': 4 * (D + 1) * J33c}),
    'TableXIX_2a_2c': dict(src='A Table XIX, p. 27', expr={'2a': I4, '2c': I4c}),
    'TableXV_entries': dict(src='A Table XV, p. 25', expr={'2a': None, '2c': None},
                            note='no (2a),(2c) entries in the delta table'),
    'TableXIV_header': dict(src='A Table XIV caption, p. 24', expr="gamma3 = a a' (a + a)^2 H^4",
                            note='(85) has (a + a\')^2; added in the verification pass'),
    'TableXV_header': dict(src='A Table XV caption, p. 25', expr='delta = (a^2 + a\'^2) H^2 nabla^2 Box'),
    'TableXV_formula': dict(src='A Table XV first row, p. 25',
                            expr='f_delta = C1a f(1a) + C3a f(3a) + Cb f(b) + C1a f(1c) + C3c f(3c)'),
    'ops80_90': dict(src='A (80)-(90), p. 10', expr={
        'alpha': '(aa\')^2 Box^2', 'beta1': '(aa\')^2 H^2 Box', 'beta2': 'aa\'(a^2+a\'^2) H^2 Box',
        'gamma1': '(aa\')^2 H^4', 'gamma2': 'aa\'(a^2+a\'^2) H^4', 'gamma3': 'aa\'(a+a\')^2 H^4 = 2gamma1+gamma2',
        'delta': '(a^2+a\'^2) nabla^2 Box', 'eps1': 'aa\' H^2 nabla^2', 'eps2': '(a^2+a\'^2) H^2 nabla^2',
        'eps3': '(a+a\')^2 H^2 nabla^2 = 2eps1+eps2', 'zeta': 'nabla^4'}),
    '91_prefactor': dict(src='A (91), p. 10', expr=-kappa_t**2,
                         note="-iM^2_3pt = -kappa~^2 (aa')^(D/2-1) { sum over the eleven X of X f_X(y) }"),
    'footnote1': dict(src='A footnote 1, p. 10',
                      expr='y ~ (x-x\')^2 at coincidence, so int d^4x\' 1/y^2 diverges logarithmically'),
}

# ---------------------------------------------------------------------------
# CORRECTED INPUTS (sequential pass): the inputs above with the ledger corrections
# of earlier tasks applied.  Only entries that change are listed.
CORRECTIONS = {
    'prefactor_66': dict(src='ledger T04-1 (A (26) = B (20); repeated in A (60), (66), (91))',
                         expr=-4 * kappa_t**2,
                         note='-4 kappa~^2 = i*i*(2 kappa~)^2 = -xi^2 kappa^2, xi = (D-2)/(4(D-1))'),
    'C1c': dict(src='ledger T04-2 (re-expansion of A (60))', expr=2 * (D - 1)**2 / ((D - 3) * (D - 2))),
    'C3c': dict(src='ledger T04-2 (re-expansion of A (60))', expr=-2 * (D - 1) / ((D - 3) * (D - 2))),
}
CORRECTED_INPUTS = dict(INPUTS)
CORRECTED_INPUTS.update(CORRECTIONS)


def as_dict(which='printed'):
    """{name: expr} for the 'printed' or the 'corrected' input set (symbolic entries only)."""
    src = INPUTS if which == 'printed' else CORRECTED_INPUTS
    return {k: v['expr'] for k, v in src.items() if not isinstance(v['expr'], str)}


if __name__ == '__main__':
    print('INPUTS')
    for k, v in INPUTS.items():
        print('  %-10s %-34s %s' % (k, v['src'], v['expr']))
    print('CORRECTIONS applied in the sequential pass (CORRECTED_INPUTS = INPUTS + these)')
    for k, v in CORRECTIONS.items():
        print('  %-12s %-62s %s' % (k, v['src'], v['expr']))
    print('PRINTED TARGETS (comparison only)')
    for k, v in PRINTED_TARGETS.items():
        print('  %-16s %-40s %s' % (k, v['src'], v['expr']))
