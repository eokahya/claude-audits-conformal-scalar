"""printed_inputs.py -- every printed input used by task T23 (Paper B, arXiv:1704.05880v3), as sympy objects.

Purpose
    Single source of the printed inputs of T23 ("Paper B: kinetic local terms, Tables III-V and the
    kinetic d1-d5").  Each item carries its source (equation/table, page of the arXiv v3 PDF).  All
    values were read from page images rendered at 200-300 dpi.

Inputs recorded here (allowed inputs of the plan entry T23)
    * Totals of Tables XI-XX (pp. 32-36): coefficients t1, t2 of  N (1/y)^(D-1)  and  N (1/y)^(D-2),
      N = H^(2D-4) pi^(-D) Gamma(D/2-1)^2, and the finite D=4 1/y parts (not used for the local terms).
    * Local parts of (145), (146) (p. 20):
          (1/y)^(D-2)  ->  K * 16(D-2) * delta^D/a^D
          (1/y)^(D-1)  ->  K * [ 8/(D-2) Box/H^2 - 8 ] (delta^D/a^D)
      with K = i H^(-D) pi^(D/2) / ((D-4)(D-3) Gamma(D/2) 4^(D/2)).   (147) (local part of (1/y)^D) is
      recorded but not needed: no Total of Tables XI-XX contains (1/y)^D.
    * (148)-(150) (p. 21): coefficient functions of the a^n -> left identities.
    * (90)-(100) (p. 12): the external operators, as lists of pieces  c * a^p  O  a'^m.
    * (57) (p. 8), (67) (p. 9): local results, in units i kappa^2 k', k' = H^(D-4)Gamma(D-1)/((4pi)^(D/2)Gamma(D/2)),
      stored per structure as (pole coefficient c of pi cot(pi D/2), finite constant, ln(aa') coefficient,
      printed power of a).
    * (72) (p. 10): its local ln(aa') part, units i kappa^2 H^2/(8 pi^2) = i kappa^2 k'(D=4).
    * (131)-(136) (pp. 18-19): counterterm Lagrangians and printed vertices (structures only).

Method: none (data).  Expected output: expected_output/printed_inputs.txt (a listing).  Runtime < 1 s.
"""
import sympy as sp

D = sp.Symbol('D')
H = sp.Symbol('H', positive=True)

# --------------------------------------------------------------------------------------------
# Structure labels used throughout T23 (all multiply delta^D(x-x'), operators act on x):
#   B2 = a^2 Box^2        HB = H^2 a^2 Box      H4 = H^4 a^2         L  = H^2 Lap
#   dB = H a d0 Box       H3d = H^3 a d0        LB = Lap Box         Ld = H a^-1 Lap d0
# Paper's d_i basis (152): d1<->B2, d2<->HB, d3<->H4, d4<->L, d5<->dB.  H3d, LB, Ld are not in it.
STRUCTS = ['B2', 'HB', 'H4', 'L', 'dB', 'H3d', 'LB', 'Ld']
STRUCT_TEX = {'B2': r'a^2\square^2', 'HB': r'H^2a^2\square', 'H4': r'H^4a^2', 'L': r'H^2\nabla^2',
              'dB': r'Ha\partial_0\square', 'H3d': r'H^3a\partial_0', 'LB': r'\nabla^2\square',
              'Ld': r'Ha^{-1}\nabla^2\partial_0'}

# --------------------------------------------------------------------------------------------
# Totals of Tables XI-XX (arXiv v3 pp. 32-36): (t1, t2, finite 1/y coefficient in units H^4/pi^4)
#   Total = N [ t1 (1/y)^(D-1) + t2 (1/y)^(D-2) ] + fin * H^4/pi^4 * (1/y)
TOTALS_SRC = {
    'alpha':  'Table XI, p.32',  'beta2': 'Table XII, p.32', 'gamma1': 'Table XIII, p.33',
    'gamma2': 'Table XIV, p.33', 'gamma3': 'Table XV, p.34', 'delta': 'Table XVI, p.34',
    'eps1':   'Table XVII, p.35', 'eps2': 'Table XVIII, p.35', 'eps3': 'Table XIX, p.36',
    'zeta':   'Table XX, p.36'}
TOTALS = {
    'alpha':  (sp.Integer(0), -D/(64*(D - 1)), sp.Integer(0)),
    'beta2':  ((D - 2)**2*D/(64*(D - 1)), -(D - 2)*(D*(D - 4) - 4)/512, sp.Integer(0)),
    'gamma1': ((D - 4)/(8*(D - 1)),
               (D - 2)*(D**5 - 9*D**4 + 16*D**3 + 84*D**2 - 136*D + 32)/(1024*(D - 1)),
               -sp.Rational(3, 128)),
    'gamma2': (-(D - 2)**2*D/32, -(D/2 - 1)**2*(D**2 - 17*D + 12)/64, sp.Rational(3, 256)),
    'gamma3': ((D - 2)**2*(D + 2)/64, -(D/2 - 1)**2*(2*D**3 - 8*D**2 + 9*D + 14)/64, sp.Rational(3, 256)),
    'delta':  (sp.Integer(0), D/(128*(D - 1)), sp.Rational(1, 96)),
    'eps1':   (-(D - 2)**2*D/(32*(D - 1)), -(D - 2)*(D**3 - 16*D + 16)/(256*(D - 1)), -sp.Rational(1, 192)),
    'eps2':   (sp.Integer(0), -(D - 2)*(D*(2*D - 7) + 4)/(128*(D - 1)), -sp.Rational(1, 96)),
    'eps3':   (-(D - 2)**2/64, sp.Integer(0), -sp.Rational(5, 384)),
    'zeta':   (sp.Integer(0), sp.Integer(0), -sp.Rational(1, 48)),
}
OPERATORS = list(TOTALS.keys())

# --------------------------------------------------------------------------------------------
# Local parts of (145)-(146) (p. 20).  Written as  (1/y)^(D-2) -> K * C145 * delta/a^D  and
# (1/y)^(D-1) -> K * [C146_box Box/H^2 + C146_1] (delta/a^D).
K = sp.I*H**(-D)*sp.pi**(D/2)/((D - 4)*(D - 3)*sp.gamma(D/2)*4**(D/2))
LOCAL_145 = 16*(D - 2)
LOCAL_146 = (8/(D - 2), sp.Integer(-8))          # (coefficient of Box/H^2, constant)
LOCAL_147 = (4/((D - 2)*(D - 1)*D), -4/((D - 1)*D))   # Box^2/H^4, Box/H^2 (not needed)
N_TOT = H**(2*D - 4)*sp.pi**(-D)*sp.gamma(D/2 - 1)**2   # common factor of the Totals
U = sp.I*H**(D - 4)*sp.gamma(D/2)/((4*sp.pi)**(D/2)*(D - 4)*(D - 3))   # unit of Tables III-V (without kappa^2)
KPRIME = H**(D - 4)*sp.gamma(D - 1)/((4*sp.pi)**(D/2)*sp.gamma(D/2))  # k' of (64)

# --------------------------------------------------------------------------------------------
# (148)-(150), p. 21: Box a^n delta = a^n (Box - [n^2+n(D-1)] H^2 - 2nH a^-1 d0) delta ;
# Box^2 a^n delta = a^n(Box^2 - 2n[3n+D-1]H^2 Box - 4nH a^-1 d0 Box + 4n^3 H^3 a^-1 d0
#                       + 4n(n-1) H^2 a^-2 Lap + n^2 [n+(D-1)]^2 H^4) delta ;
# Box a^n d0 delta = a^n (Box - n[n+(D-1)] H^2 - 2nH a^-1 d0) d0 delta.
def id148(n):
    """(148): coefficients relative to a^n: {Box, H^2, H a^-1 d0}."""
    return {'Box': 1, 'H2': -(n**2 + n*(D - 1)), 'Hd0': -2*n}

def id149(n):
    """(149): coefficients relative to a^n."""
    return {'Box2': 1, 'H2Box': -2*n*(3*n + D - 1), 'Hd0Box': -4*n, 'H3d0': 4*n**3,
            'H2Lap': 4*n*(n - 1), 'H4': n**2*(n + D - 1)**2}

# --------------------------------------------------------------------------------------------
# (90)-(100), p. 12.  Each operator = sum of pieces (c, p, O, m):  c * a^p * O * a'^m, where O acts on
# x only and the a'^m commutes with O (a' = a(eta')).  Placement: all scale factors to the LEFT of the
# derivatives, as in (83) and the first line of (151).
OPS = {
    'alpha':  [(1, D/2 + 1, 'BB', D/2 + 1)],                                        # (aa')^{D/2+1} Box^2
    'beta1':  [(1, D/2 + 1, 'B', D/2 + 1)],                                         # (91) (not used: no beta1 term in the kinetic part)
    'beta2':  [(1, D/2 + 2, 'B', D/2), (1, D/2, 'B', D/2 + 2)],                     # (aa')^{D/2}(a^2+a'^2) H^2 Box
    'gamma1': [(1, D/2 + 1, '1', D/2 + 1)],                                         # (aa')^{D/2+1} H^4
    'gamma2': [(1, D/2 + 2, '1', D/2), (1, D/2, '1', D/2 + 2)],                     # (aa')^{D/2}(a^2+a'^2) H^4
    'gamma3': [(1, D/2 + 2, '1', D/2), (2, D/2 + 1, '1', D/2 + 1), (1, D/2, '1', D/2 + 2)],
    'delta':  [(1, D/2 + 1, 'LB', D/2 - 1), (1, D/2 - 1, 'LB', D/2 + 1)],           # (aa')^{D/2-1}(a^2+a'^2) Lap Box
    'eps1':   [(1, D/2, 'L', D/2)],                                                 # (aa')^{D/2} H^2 Lap
    'eps2':   [(1, D/2 + 1, 'L', D/2 - 1), (1, D/2 - 1, 'L', D/2 + 1)],             # (aa')^{D/2-1}(a^2+a'^2) H^2 Lap
    'eps3':   [(1, D/2 + 1, 'L', D/2 - 1), (2, D/2, 'L', D/2), (1, D/2 - 1, 'L', D/2 + 1)],
    'zeta':   [(1, D/2 - 1, 'LL', D/2 - 1)],                                        # (aa')^{D/2-1} Lap^2
}
# H-power carried by each O (so that O*H^power has the dimension of Box^2)
OP_HPOW = {'BB': 0, 'B': 2, '1': 4, 'LB': 0, 'L': 2, 'LL': 0}

# --------------------------------------------------------------------------------------------
# (57), p. 8, and (67), p. 9: units i kappa^2 k'.  Per structure: (c, const, lnc, apow) meaning
#   [c * pi cot(pi D/2) + const + lnc * ln(aa')] * (structure with a^apow in place of a^2 or a).
# The finite constants and ln coefficients are D=4 numbers (the printed equations end in +O(D-4)).
EQ57 = {
    'HB':  (D*(D - 5)/4, sp.Integer(0), -sp.Rational(1, 4), D/2),
    'H3d': (D - 2, -sp.Rational(1, 2), -sp.Rational(1, 2), D/2 - 1),
    'L':   (-D*(D - 5)/4, sp.Integer(0), -sp.Rational(1, 2), sp.Integer(0)),
}
CA = (D - 1)/(D - 3)
CC = 2*(D - 2)/(D - 3)
EQ67 = {   # -i kappa^2 k' { [Pc C_A + 2] H^2 a^{D/2} Box + [Pc C_A (D-2) + 4] H^3 a^{D/2-1} d0
           #                 - [Pc C_A (D-2)(3D-8)/4 + 4] H^4 a^{D/2} - [Pc C_A + 5/2] H^2 Lap }
    'HB':  (-CA, sp.Integer(-2), sp.Integer(0), D/2),
    'H3d': (-CA*(D - 2), sp.Integer(-4), sp.Integer(0), D/2 - 1),
    'H4':  (CA*(D - 2)*(3*D - 8)/4, sp.Integer(4), sp.Integer(0), D/2),
    'L':   (CA, sp.Rational(5, 2), sp.Integer(0), sp.Integer(0)),
}
# (72), p. 10, local part: kappa^2 (H^2/8pi^2) ln(aa') [3a^2 Box + 6 H a d0 - 6 H^2 a^2 - Lap] i delta^4
# -> units i kappa^2 k'(4) = i kappa^2/(8 pi^2):  ln coefficients per structure.
EQ72_LOC = {'HB': (sp.Integer(0), sp.Integer(3)), 'H3d': (sp.Integer(0), sp.Integer(6)),
            'H4': (sp.Integer(0), sp.Integer(-6)), 'L': (sp.Integer(0), sp.Integer(-1))}   # (const, lnc)

# --------------------------------------------------------------------------------------------
# (131)-(136), pp. 18-19 (structures only; used in check_symmetry.py)
COUNTERTERM_LAGRANGIANS = {
    'c1': '(1/2) c1 kappa^2 Box(phi) Box(phi) a^2',
    'c2': '-(1/2) c2 kappa^2 H^2 d_mu phi d^mu phi',
    'c3': '(1/2) c3 kappa^2 H^4 phi^2 a^2',
    'c4': '-(1/2) [c4] kappa^2 H^2 grad phi . grad phi  (c4 missing in print)'}
PRINTED_VERTICES = {   # i c_i kappa^2 x {structure: coefficient}
    'c1': {'B2': 1, 'HB': D - 2, 'dB': 2*(D - 2)},   # (132)
    'c2': {'HB': 1},                                 # (133)
    'c3': {'H4': 1},                                 # (134)
    'c4': {'L': 1},                                  # (136)
}

DEFAULT_INPUTS = {
    'totals': {X: (TOTALS[X][0], TOTALS[X][1]) for X in OPERATORS},
    'local145': LOCAL_145,
    'local146': LOCAL_146,
    'tables_sign': 1,           # +1: Tables enter -iM^2 with +kappa^2 (as (151), Tables III-V, (154)-(156));
                                # -1: literal printed (103)
    'eq57': EQ57,
    'eq67': EQ67,
    'eq72': EQ72_LOC,
    'a_reading': 'a2',          # 'a2': a^{D/2}->a^2, a^{D/2-1}->a (as (152)-(157)); 'literal': keep a^{D/2}
}

if __name__ == '__main__':
    print('T23 printed inputs (Paper B arXiv:1704.05880v3)')
    print('Totals (t1 = coeff of N(1/y)^(D-1), t2 = coeff of N(1/y)^(D-2), fin = coeff of H^4/pi^4 1/y):')
    for X in OPERATORS:
        t1, t2, fin = TOTALS[X]
        print(f'  {X:7s} [{TOTALS_SRC[X]}]  t1 = {sp.factor(t1)} ;  t2 = {sp.factor(t2)} ;  fin = {fin}')
    print('Local part of (145):  (1/y)^(D-2) -> K *', LOCAL_145, '* delta/a^D')
    print('Local part of (146):  (1/y)^(D-1) -> K * [', LOCAL_146[0], 'Box/H^2 +', LOCAL_146[1], '] delta/a^D')
    print('K =', K)
    print('N*K / U =', sp.simplify(sp.gammasimp(N_TOT*K/U)), '  (expected 4/(D-2)^2)')
    print('(148) n-coefficients:', id148(sp.Symbol('n')))
    print('(149) n-coefficients:', id149(sp.Symbol('n')))
    print('(57) per structure (c of pi cot, const, ln(aa\') coeff, printed a-power):')
    for k, v in EQ57.items():
        print('   ', k, v)
    print('(67) per structure:')
    for k, v in EQ67.items():
        print('   ', k, v)
    print('(72) local (const, ln(aa\') coeff), units i kappa^2/(8 pi^2):', EQ72_LOC)
    print('Printed counterterm vertices (132)-(136):', PRINTED_VERTICES)
