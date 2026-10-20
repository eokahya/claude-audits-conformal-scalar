"""printed_targets.py -- the printed TARGETS of task T13 (Paper B (17), (49)-(54), (57)).

Purpose
    Transcriptions (from 400-dpi renders of PAPERS/P2_1704.05880v3.pdf, pp. 4, 7, 8)
    of the equations T13 has to derive.  They are used ONLY for the comparison
    step (compare_targets.py, check_06_chain_57.py); derived.py never imports them.

Content (Paper B, arXiv v3)
    (17) p.4  -iM^2_K4pt = (i/8)k^2 d^mu[i[^a_a D^r_r](x;x') d_mu delta]
                         - (i/4)k^2 d^mu[i[^ab D_ab](x;x') d_sigma delta]
                         - (i/4)k^2 d^rho[i[^a_a D^{rho sigma}](x;x') d_mu delta]
                         + i k^2 d^mu[i[_ab D^{rho sigma}](x;x') d_sigma delta]
              (indices as printed; only the four numerical coefficients are machine-readable)
    (49)-(51) p.7  coincidence limits of i Delta_A, i Delta_B, i Delta_C
    (52) p.7  the four contractions (A coefficients exact in D; finite parts at D = 4)
    (53) p.7  -iM^2_K4pt = i k^2 k Pc [D(D-1)/4 - D] d^mu d_mu delta
                         - i k^2 H^2/(4 pi^{D/2}) { [D(D-1)/4 - D] d^mu[ln a d_mu] delta + (1/4) d_0^2 delta } + O(D-4)
    (54) p.7  d_mu d^mu delta = [-d_0^2 + nabla^2] delta ;
              d^mu[ln a d_mu] delta = -[ H a d_0 + (1/2) ln(aa') a^2 Box + (D-2)/2 ln(aa') H a d_0 - ln(aa') nabla^2 ] delta
    (57) p.8  -iM^2_K4pt = i k^2 (k/H^2) { [Pc D(D-5)/4 - ln(aa')/4] H^2 a^{D/2} Box
                         + [Pc (D-2) - 1/2 - ln(aa')/2] H^3 a^{D/2-1} d_0
                         - [Pc D(D-5)/4 + ln(aa')/2] H^2 nabla^2 } delta + O(D-4)
    with k = H^{D-2} Gamma(D-1)/((4pi)^{D/2} Gamma(D/2)) and Pc = pi cot(pi D/2).

Runtime
    < 1 s.
"""
import sympy as sp

D = sp.Symbol('D')
H = sp.Symbol('H', positive=True)
Pc = sp.Symbol('Pc')
h = sp.Symbol('h')          # h = H^2/(16 pi^2)

TARGETS = {
    # (17): coefficients of the four structures (1) eta h^2-type, (2) h.h-type, (3) h h^{mn}-type, (4) h^{mr}h_r^n-type
    'eq17_coeffs': (sp.I/8, -sp.I/4, -sp.I/4, sp.I),
    # (49)-(51): in units of k (Lambda/k, b/k, c/k), D=4 values of b, c in units of h
    'eq49_over_k': -Pc + 2*sp.log(sp.Symbol('a', positive=True)),
    'eq50_over_k': -1/(D - 2), 'eq50_D4': -h,
    'eq51_over_k': 1/((D - 2)*(D - 3)), 'eq51_D4': +h,
    # (52): A coefficients and D=4 finite parts (units of h); tensor structure as printed
    'eq52': {
        'X1': {'A': -4*(D - 1)/(D - 3), 'fin': 4*h},
        'X2': {'A': (D - 1)*(D**2 - 3*D - 2)/(D - 3), 'fin': -2*h},
        # third line: printed with NO tensor on the A part; finite part [2 d^r_0 d^s_0 + etabar^{rs}] h
        'X3': {'A': -4/(D - 3), 'A_tensor': 'none printed', 'fin_d0d0': 2*h, 'fin_etabar': 1*h},
        # fourth line: (D^2-3D-2)/(D-3) deltabar^s_a; finite - d^s_0 d^0_a H^2/(8 pi^2) = -2h d^s_0 d^0_a
        'X4': {'A': (D**2 - 3*D - 2)/(D - 3), 'A_tensor': 'deltabar', 'fin_d0d0': -2*h, 'fin_deltabar': 0},
    },
    # (53): [D(D-1)/4 - D] in front of both structures; extra (1/4) d_0^2 in the finite bracket;
    #       finite prefactor -i k^2 H^2/(4 pi^{D/2}) -> -2 i k^2 k at D = 4
    'eq53': {'pole_bracket': D*(D - 1)/4 - D, 'fin_bracket_lnterm': D*(D - 1)/4 - D,
             'fin_d0d0': sp.Rational(1, 4), 'fin_prefactor_over_k_D4': -2},
    # (54) second line, as the coefficients of [H a d_0, ln(aa') a^2 Box, ln(aa') H a d_0, ln(aa') nabla^2] delta
    'eq54b': {'Had0': -1, 'ln_a2Box': -sp.Rational(1, 2), 'ln_Had0': -(D - 2)/2, 'ln_lap': +1},
    # (57): bracket coefficients, prefactor i kappa^2 k / H^2, operators H^2 a^{D/2} Box, H^3 a^{D/2-1} d_0, H^2 nabla^2
    'eq57': {'Box': {'pole': D*(D - 5)/4, 'ln': -sp.Rational(1, 4), 'const': 0, 'a_power': D/2},
             'd0': {'pole': D - 2, 'ln': -sp.Rational(1, 2), 'const': -sp.Rational(1, 2), 'a_power': D/2 - 1},
             'lap': {'pole': -D*(D - 5)/4, 'ln': -sp.Rational(1, 2), 'const': 0, 'a_power': 0},
             'H4a2': {'pole': 0, 'ln': 0, 'const': 0}},
}

SOURCES = {'eq17_coeffs': 'B (17), p.4', 'eq49_over_k': 'B (49), p.7', 'eq50_over_k': 'B (50), p.7',
           'eq51_over_k': 'B (51), p.7', 'eq52': 'B (52), p.7', 'eq53': 'B (53), p.7',
           'eq54b': 'B (54), p.7', 'eq57': 'B (57), p.8'}

if __name__ == '__main__':
    for kk, vv in TARGETS.items():
        print(f"{kk:12s} [{SOURCES.get(kk, '')}]: {vv}")
