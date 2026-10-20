"""printed_targets.py -- printed TARGETS of task T10 and printed local divergences, for comparison only.

Never used as inputs of a derivation.  All values were read from page renders (200-400 dpi) of
Paper A = arXiv:1409.7753v2, Paper B = arXiv:1704.05880v3, Paper C = arXiv:1708.01831v3.

Vertex vectors are coefficient lists over the structures (all a's to the left, acting on delta^D):
    S1 = a^2 Box^2, S2 = H^2 a^2 Box, S3 = H^4 a^2, S4 = H^2 Lap, S5 = H a d_0 Box, S6 = H^3 a d_0
and multiply  i c_k kappa^2  (the printed i delta^2 Delta S_k / delta phi delta phi').

Contents: printed vertices A (94)-(96),(103), B (132)-(134),(136); bookkeeping of A (123),(128),(129),
B (152),(159),(165),(171)-(174), C (34),(40)-(43); local parts of the worked examples A (119), B (151), B (158);
A Tables I-III (rows alpha..gamma2) and totals; B Table III/V alpha entries, Tables VII/VIII beta1 entries,
B table totals; printed d_i of A (124)-(127), B (166)-(167), C (35)-(36).
Correction log: B_TABLE_ALPHA['S3'] was first transcribed as -D(D-2)^3/(16(D-1)); the 400 dpi render of
B v3 p. 21 reads -D^3(D-2)/(16(D-1)) (fixed).
"""
import sympy as sp

D = sp.Symbol('D')
R = sp.Rational

# ---------------------------------------------------------------- printed counterterm vertices
VERTICES = {
    'A (94)':  [1, 0, 0, 0, 0, 0],                       # i c1 k^2 a^2 Box^2 delta^D
    'A (95)':  [0, 1, 0, 0, 0, 0],                       # i c2 k^2 H^2 a^2 Box delta^D
    'A (96)':  [0, 0, 1, 0, 0, 0],                       # i c3 k^2 H^4 a^2 delta^D
    'A (103)': [0, 0, 0, 1, 0, 0],                       # i c4 k^2 H^2 Lap delta^D
    'B (132)': [1, D - 2, 0, 0, 2*(D - 2), 0],           # i c1 k^2 [a^2 Box^2 + (D-2)H^2 a^2 Box + 2(D-2) H a d0 Box]
    'B (133)': [0, 1, 0, 0, 0, 0],
    'B (134)': [0, 0, 1, 0, 0, 0],
    'B (136)': [0, 0, 0, 1, 0, 0],
}
VERTEX_OF = {'A (94)': 'P1', 'A (95)': 'P2', 'A (96)': 'P3', 'A (103)': 'P4',
             'B (132)': 'P1', 'B (133)': 'P2', 'B (134)': 'P3', 'B (136)': 'P4'}

# ---------------------------------------------------------------- renormalization bookkeeping (printed)
# -iM^2_reg (local divergent part) = sign * i kappa^2 * sum_j d_j S_j ; counterterm choices; renormalized family
BOOKKEEPING = {
    'A': {'reg_sign': -1, 'structs': [1, 2, 3, 4],          # A (123): -i k^2 a^2 (d1 Box^2 + d2 H^2 Box + d3 H^4 + d4 H^2 Lap/a^2)
          'vertices': ['A (94)', 'A (95)', 'A (96)', 'A (103)'],
          'choice': 'c_i = -d_i + Dc_i (i=1..4)',            # A (128)
          'ren_sign': -1, 'ren': {1: 'Dc1', 2: 'Dc2', 3: 'Dc3', 4: 'Dc4'}},   # A (129)
    'B': {'reg_sign': +1, 'structs': [1, 2, 3, 4, 5],       # B (152)/(159)/(165): +i k^2 a^2 (... + d5 H d0 Box/a)
          'vertices': ['B (132)', 'B (133)', 'B (134)', 'B (136)'],
          'choice': 'c_i = -d_i + Dc_i (i=1,3,4); c2 = -d2 + (D-2) d1 + Dc2',   # B (171)-(172)
          'ren_sign': +1, 'ren': {1: 'Dc1', 2: 'Dc2', 3: 'Dc3', 4: 'Dc4', 5: '4*Dc1'}},  # B (174) at D=4
    'C': {'reg_sign': +1, 'structs': [1, 2, 3, 4, 5],       # C (34)
          'vertices': ['B (132)', 'B (133)', 'B (134)', 'B (136)'],   # C shows no vertices; (41),(42) presuppose B (132)
          'choice': 'c_i = -d_i + Dc_i (i=1,3,4); c2 = -d2 + (D-2) d1 + Dc2',   # C (40)-(41)
          'ren_sign': +1, 'ren': {1: 'Dc1', 2: 'Dc2', 3: 'Dc3', 4: 'Dc4', 5: '4*Dc1'}},  # C (43) = C (11)
}

# ---------------------------------------------------------------- printed local parts of worked examples
# A (119): braces {...}, overall factor -(D+2)(D+4)/(2^5 (D-2)^3 (D+1)) * i H^(D-4) Gamma(D/2)/((4 pi)^(D/2)(D-4)(D-3)).
# It is the localisation of a^(D/2+1) 16(D-2) Box^2 a^(D/2+1) delta^D/a^D (A (118)).
A119_BRACES = [16*(D - 2), -8*(D - 2)**2*(D - 4), -(D - 2)**2*D**2, 16*(D - 2)*D, 32*(D - 2)**2, -8*(D - 2)**4]
A119_EXPECTED_MULTIPLE_OF_IMAGE2 = 16*(D - 2)
# B (151): braces {...} (first term printed with a stray H^2), factor i H^(D-4) Gamma(D/2)/((4 pi)^(D/2)(D-4)(D-3)).
# It is the localisation of -D H^(2D-4) Gamma(D/2-1)^2/(64(D-1)pi^D) (aa')^(D/2+1) Box^2 (1/y)^(D-2).
B151_BRACES = [-D/(D**2 - 3*D + 2), D*(D - 4)/(2*(D - 1)), sp.Integer(1), D/(D - 1), -2*D/(D - 1), -D*(D - 2)/(D - 1)]
B151_EXPECTED_MULTIPLE_OF_IMAGE2 = -D/((D - 1)*(D - 2))
# B Tables III (H^4 a^2), V (H^2 Lap) entries of the alpha row (read at 400 dpi, B v3 pp. 21-22):
B_TABLE_ALPHA = {'S3': -D**3*(D - 2)/(16*(D - 1)), 'S4': D/(D - 1)}
# B (158): beta1 example of the cross part.  Braces {...}, prefactor -i H^(D-4) Gamma(D/2-1)/((4 pi)^(D/2)(D-4)(D-3));
# printed: 16(D-1) H^2 a^2 Box + 4D(D-2)(D-1) H^4 a + 16(D-2)(D-1) H^3 a d0   ('H^4 a' read as H^4 a^2).
# It is the localisation of -(D-1) H^(2D-4) Gamma(D/2-1)^2/(2 pi^D) (aa')^(D/2+1) H^2 Box (1/y)^(D-2).
B158_BRACES = [sp.Integer(0), 16*(D - 1), 4*D*(D - 2)*(D - 1), sp.Integer(0), sp.Integer(0), 16*(D - 2)*(D - 1)]
B158_EXPECTED_MULTIPLE_OF_H2_IMAGE1 = 16*(D - 1)
# B Tables VII (H^4 a^2) and VIII (H^2 a^2 Box), beta1 row (units i kt^2 H^(D-4) Gamma(D/2)/((4pi)^(D/2)(D-4)(D-3))):
B_TABLE_BETA1 = {'S3': -8*D*(D - 1), 'S2': -32/(D - 2)}

# ---------------------------------------------------------------- A Tables I-III (units i kt^2 H^(D-4) Gamma(D/2)/((4pi)^(D/2)(D-4)(D-3)))
A_TABLES = {   # row: [S1 (Tab II c1), S2 (Tab II c2), S3 (Tab I), S4 (Tab II c3), S5 (Tab III c1), S6 (Tab III c2)]
    'alpha': [-(D + 2)*(D + 4)/(2*(D - 2)**2*(D + 1)), (D - 4)*(D + 2)*(D + 4)/(4*(D - 2)*(D + 1)),
              D**2*(D + 2)*(D + 4)/(32*(D - 2)*(D + 1)), -D*(D + 2)*(D + 4)/(2*(D - 2)*(D + 1)),
              -(D + 2)*(D + 4)/((D - 2)*(D + 1)), (D - 2)*(D + 2)*(D + 4)/(4*(D + 1))],
    'beta1': [0, (D - 1)*(D + 2)*(D + 4)/(2*(D - 2)*(D + 1)), (D - 1)*D*(D + 2)*(D + 4)/(8*(D + 1)), 0,
              0, (D - 1)*(D + 2)*(D + 4)/(2*(D + 1))],
    'beta2': [0, -(D + 2)*(D + 4)/(2*(D + 1)), -(D + 2)*(D + 4)*(D**2 - 2*D - 4)/(8*(D + 1)), 0,
              0, -(D - 2)*(D + 2)*(D + 4)/(2*(D + 1))],
    'gamma1': [(D - 20)*(D + 2)/(2*(D - 2)**2*(D + 1)), (D**5 - 37*D**4 + 116*D**3 - 172*D**2 - 496*D + 576)/(8*(D - 2)**2*(D + 1)),
               D*(D**5 - 35*D**4 + 67*D**3 - 2*D**2 - 264*D - 64)/(32*(D - 2)*(D + 1)), (D - 20)*D*(D + 2)/(2*(D - 2)*(D + 1)),
               (D - 20)*(D + 2)/((D - 2)*(D + 1)), (D**5 - 37*D**4 + 112*D**3 - 92*D**2 - 480*D + 256)/(8*(D - 2)*(D + 1))],
    'gamma2': [12*(D + 2)/((D - 2)**2*(D + 1)), (D**4 + 12*D**3 - 5*D**2 - 40*D - 184)/((D - 2)**2*(D + 1)),
               (2*D**6 + 35*D**5 - 108*D**4 - 144*D**3 + 384*D + 704)/(8*(D - 2)**2*(D + 1)), 12*(D**3 + 8)/((D - 2)**2*(D + 1)),
               24*(D + 2)/((D - 2)*(D + 1)), (D**4 + 12*D**3 - 5*D**2 - 64*D - 232)/((D - 2)*(D + 1))],
}
# Table II, H^2 Lap column, rows eps1, eps2, eps3 (zero in all other columns of Tables I-III)
A_TABLE_II_EPS_S4 = [(D**4 + 12*D**3 - 24*D**2 - 20*D + 16)/((D - 2)*(D**2 - 1)), -(13*D**2 + 6*D - 16)/(D**2 - 1),
                     2*(D - 2)*(D + 2)*(D + 4)/(D**2 - 1)]
A_TOTALS = {'S1': sp.Integer(0), 'S2': (D - 4)*(D**4 - 23*D**3 + 124*D**2 + 260*D + 208)/(8*(D - 2)**2*(D + 1)),
            'S3': (D**7 - 29*D**6 + 282*D**5 - 540*D**4 - 856*D**3 + 224*D**2 + 1664*D + 3328)/(32*(D - 2)**2*(D + 1)),
            'S4': (3*D**5 - 3*D**4 - 34*D**3 + 96*D**2 + 112*D - 192)/((D - 2)**2*(D**2 - 1)),
            'S5': sp.Integer(0), 'S6': (D - 4)*(D**4 - 23*D**3 + 124*D**2 + 356*D + 400)/(8*(D - 2)*(D + 1))}
# A (126), (127): d3, d4 closed forms (units H^(D-4)/(4pi)^(D/2)); (123) writes -i k^2 a^2 (d_i ...)
A_D_CLOSED = {'d3': (D**7 - 29*D**6 + 282*D**5 - 540*D**4 - 856*D**3 + 224*D**2 + 1664*D + 3328)*sp.gamma(D/2)
                    /(2**11*(D - 4)*(D - 3)*(D - 1)**2*(D + 1)),
              'd4': (3*D**5 - 3*D**4 - 34*D**3 + 96*D**2 + 112*D - 192)*sp.gamma(D/2)/(2**6*(D - 4)*(D - 3)*(D - 1)**2*(D**2 - 1))}

# ---------------------------------------------------------------- B tables, totals (Tables IV, V: units i k^2 ...; VIII, IX: i kt^2 ...)
B_TOTALS = {
    'kinetic': {'S1': sp.Integer(0), 'S2': (D**5 - 3*D**4 - 14*D**3 + 82*D**2 - 60*D + 24)/(4*(D - 2)*(D - 1)**2),
                'S5': sp.Integer(0)},
    'cross': {'S1': -8/(D - 2), 'S2': (2*D**3 - 8*D**2 - 48*D + 168)/(D - 2), 'S5': sp.Integer(-16)},
}
# rows of the H^2 a^2 Box columns (to test the totals used above): Table IV (alpha, beta2, gamma1, gamma2), B v3 p. 22;
# Table VIII (beta1, beta2, gamma1, gamma2, gamma3), B v3 p. 25
B_S2_ROWS = {
    'kinetic': [D*(D - 4)/(2*(D - 1)), (D**5 - 6*D**4 + 5*D**3 + 34*D**2 - 12*D + 8)/(4*(D - 2)*(D - 1)**2),
                (D**3 + 4*D - 8)/(4*(D - 2)*(D - 1)), sp.Integer(-1)],
    'cross': [-32/(D - 2), -(2*D**3 - 6*D**2 - 36*D + 96)/(D - 2), -4*(D**2 + 3*D + 1)/(D - 2),
              2*(D**2 + 4*D + 2)/(D - 2), 4*(D**2 + 4*D - 10)/(D - 2)],
}

# ---------------------------------------------------------------- printed d_i (units H^(D-4)/(4 pi)^(D/2)); pole parts used only
g_E = sp.Symbol('gamma_E')
C_D = {   # Paper C (35), (36) (= Erratum (1), (2))
    'd1': -(D - 2)/(2*(D - 4)*(D - 3)*(D - 1)) + g_E/6,
    'd2': (8*D**8 - 127*D**7 + 782*D**6 - 2465*D**5 + 4386*D**4 - 4536*D**3 + 2848*D**2 - 1016*D + 192)
          /(2**4*(D - 4)*(D - 3)*(D - 1)**3) - R(327, 80) - R(98, 9)*g_E,
}
B_D = {   # Paper B (166) = (160) first form; (167) first form (pi cot(pi D/2) -> 2/(D-4) + O(D-4) at the pole)
    'd1': sp.gamma(D/2)/((D - 4)*(D - 3))*(-(D - 2)/(8*(D - 1)**2)),
    'd2_pole_part': sp.gamma(D/2)/((D - 4)*(D - 3))*(D**6 - D**5 + 28*D**4 + 56*D**3 + 60*D**2 + 288*D - 144)/(32*(D - 2)*(D - 1)**3)
                    + sp.gamma(D - 1)/sp.gamma(D/2)*(D*(D - 5)/4 - (D - 1)/(D - 3))*2/(D - 4),
}
A_D = {'d1': sp.Integer(0), 'd2': R(7, 80)}   # Paper A (124), (125) (finite)
A_FINITE_H3 = R(9, 40)                         # Paper A (123): (9 i k^2/40)(H^3 a/16 pi^2) d0 delta^4

if __name__ == '__main__':
    for k, v in VERTICES.items():
        print('%-8s vertex vector (S1..S6) = %s' % (k, v))
    print('A (119) braces:', A119_BRACES)
    print('B (151) braces:', B151_BRACES)
    print('B (158) braces:', B158_BRACES)
    print('B Table III/V alpha (S3, S4):', B_TABLE_ALPHA, '| B Tables VII/VIII beta1 (S3, S2):', B_TABLE_BETA1)
