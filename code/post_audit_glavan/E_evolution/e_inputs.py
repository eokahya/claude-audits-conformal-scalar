"""e_inputs.py -- task E (post-audit): every printed or audit value used by the E scripts, with its source.

Purpose
    One place for the inputs of the three late-time computations of task E:
      (1) Paper C as printed: C (43) local line, C (44), C (56), C (58), Erratum (6), (7);
      (2) Glavan, Miao, Prokopec, Woodard (GMPW), Phys. Rev. D 101, 106016 (2020), arXiv:2003.02549v2:
          the renormalized self-mass (115), the counterterm (114) and the finite local part of (99);
      (3) the audit's corrected result (fixed; taken from the audit's ledger and stored outputs).
    Nothing here is derived; the E scripts derive everything else.

Provenance
    GMPW was not used during the audit (no agent had it or web access; the audit's findings were fixed at
    10:17 and the paper was supplied at 16:20 local time on 20 Oct 2026). Task E is a post-audit comparison;
    nothing in the audit was changed.

Transcriptions (read for task E from 200 dpi renders)
    Paper C = S. Boran, E. O. Kahya, S. Park, arXiv:1708.01831v3 (= Phys. Rev. D 96, 105003 (2017) with all
    Erratum changes), p. 6 ((43), (44)) and p. 8 ((56), (58)); Erratum = Phys. Rev. D 98, 029903(E) (2018),
    p. 1 ((6), (7), identical to C (56), (58)).  GMPW arXiv:2003.02549v2, printed p. 17 ((98), (99)),
    p. 19 ((106)-(114) and the local lines of (115)), p. 20 (nonlocal lines of (115), (116)-(121)).
    The printed rows of C Tables I-III and the Totals of Tables VIII-X are not repeated here: they are taken
    from printed_G10.py (an unchanged copy of the audit's G10 transcription, 300 dpi).

Conventions (identical in Papers A-C, GMPW and the audit)
    rescaled field phi~ = a phi (D = 4), conformal time eta = -1/(H a), spacelike metric, kappa^2 = 16 pi G;
    definition sign of -iM~^2; Schwinger-Keldysh retarded kernel M~^2_ret = M~^2_{++} + M~^2_{+-};
    tree mode u~0 = exp(-i k eta)/sqrt(2k); u_CC = u~/a (physical frame).
    Mode equation (audit T29, corrected operator):  [d_t^2 + H d_t + k^2/a^2] u~1 = R,
    R = -a^-2 int d eta' u~0 int d^3x' M~^2_ret exp(i k.(x'-x)).
    Units used by all E scripts: H = 1; R in kappa^2 u0(0,k) H^4/(4 pi)^2; u~1/u~0 in kappa^2 H^2/(4 pi)^2
    (= G H^2/pi).

Expected result: no output when imported (python3 e_inputs.py prints a summary).
"""
import sympy as sp

R = sp.Rational
pi = sp.pi
dc1, dc2, dc3, dc4 = sp.symbols('Delta_c1 Delta_c2 Delta_c3 Delta_c4', real=True)

# --------------------------------------------------------------------------------------------- Paper C
PAPER_C = {
    # C (56) = Erratum (6):  u~ ~ (1/sqrt(2k)) {1 - (kappa^2 H^2/pi^2) [X1 a ln a + X2 a]}
    'C56': dict(src='C (56), p. 8 = Erratum (6), p. 1', outer_sign=-1,
                X1=-R(3603, 2**9*15), X2=R(50033, 2**10*15)),
    # C (58) = Erratum (7):  u_CC ~ (1/sqrt(2k)) {1/a + G H^2 [c1 ln a - c2 - (Dc4 - 3/4) ln(a)/a] + O(G^2H^4)}
    'C58': dict(src='C (58), p. 8 = Erratum (7), p. 1',
                c1=R(3603, 2**5*15)/pi, c2=R(50033, 2**6*15)/pi, c_loc=1),
    # C (44):  u~_local ~ (1/sqrt(2k)) {1 - (kappa^2 H^2/(2^4 pi^2)) (Dc4 - 3/4) ln a}
    'C44': dict(src='C (44), p. 6', lna_coef_in_kappa2H2_over_16pi2=-(dc4 - R(3, 4))),
    # C (27): printed friction coefficient (the corrected value is 1: audit S39 = T29-1)
    'C27_friction_printed': 3,
    # C (43): renormalized local part, units i kappa^2 (4 pi)^-2 (times delta^4); Delta c family in units i kappa^2.
    #   i kappa^2 a^2 (Dc1 Box^2 + Dc2 H^2 Box + Dc3 H^4 + Dc4 (H^2/a^2) Lap + 4 Dc1 (H/a) d0 Box) delta^4
    #   + i kappa^2 (4pi)^-2 a^2 ( (11/4) ln(aa') H^2 Box + [9/40 + (11/2) ln(aa')] (H^3/a) d0
    #                              + [2 - 6 ln(aa')] H^4 - (3/2) ln(aa') (H^2/a^2) Lap ) delta^4
    # in the T10 structures S1 = a^2 Box^2, S2 = H^2 a^2 Box, S3 = H^4 a^2, S4 = H^2 Lap, S5 = H a d0 Box,
    # S6 = H^3 a d0, as {structure: (weight, coefficient)}; weight '1' or 'ln' (= ln(aa')); units i kappa^2/(4pi)^2,
    # the Delta c's multiplied by (4 pi)^2.
    'C43_local': dict(src='C (43), p. 6', terms=[
        (1, '1', (4*pi)**2*dc1), (5, '1', 4*(4*pi)**2*dc1), (2, '1', (4*pi)**2*dc2), (3, '1', (4*pi)**2*dc3),
        (4, '1', (4*pi)**2*dc4),
        (2, 'ln', R(11, 4)), (6, '1', R(9, 40)), (6, 'ln', R(11, 2)), (3, '1', 2), (3, 'ln', -6),
        (4, 'ln', -R(3, 2))]),
}

# ------------------------------------------------------------------------------------------------ GMPW
GMPW = {
    'eq115_local': dict(
        src='GMPW (115), p. 19',
        latex=r"\kappa^2\partial^2\partial'^2\{[\ln(aa')/(96\pi^2)-\alpha_{fin}]\,i\delta^4/(aa')\}"
              r"+\kappa^2H^2\partial\cdot\partial'\{[19\ln(aa')/(96\pi^2)+\beta_{fin}]\,i\delta^4\}"
              r"-\kappa^2H^2\vec\nabla\cdot\vec\nabla'\{[5\ln(aa')/(16\pi^2)+\gamma_{fin}]\,i\delta^4\}"
              r"-\delta_{fin}\kappa^2H^4a^2\,i\delta^4",
        # (coefficient of ln(aa'), sign in front of the constant) per structure
        alpha=(R(1, 96)/pi**2, -1), beta=(R(19, 96)/pi**2, +1), gamma=(R(5, 16)/pi**2, +1)),
    'eq115_nonlocal': dict(
        src='GMPW (115), p. 20 (identical to the nonlocal lines of (99), p. 17)',
        latex=r"+\frac{\kappa^2\partial^2\partial'^2}{384\pi^4}\Big(\frac{1}{aa'}\partial^2\Big[\frac{\ln(\mu^2\Delta x^2)}"
              r"{\Delta x^2}\Big]\Big)-\frac{\kappa^2H^2(19\partial^4-18\nabla^2\partial^2)}{384\pi^4}\Big[\frac{\ln(\mu^2"
              r"\Delta x^2)}{\Delta x^2}\Big]+\frac{\kappa^2H^2\partial^2\nabla^2}{16\pi^4}\Big[\frac{\frac12\ln(\frac14H^2"
              r"\Delta x^2)+1}{\Delta x^2}\Big]",
        T1=R(1, 384), T2=(-R(19, 384), R(18, 384)), T3=R(1, 16)),     # coefficients of kappa^2/pi^4 (x H^2 for T2, T3)
    'eq114': dict(src='GMPW (114), p. 19', expr='delta = 0 + kappa^2/(24 pi^2) + delta_fin',
                  finite_part=R(1, 24)/pi**2),
    'eq99_finite_local': dict(src='GMPW (99), p. 17',
                              expr='(kappa^2 H^2/(12 pi^2)) [(139/24) d^2 - (17/4) Lap + (1/2) H^2 a^2] i delta^4',
                              H4a2=R(1, 12)/pi**2*R(1, 2)),
    'eq98_bb_H4a2': dict(src='GMPW (98), p. 17', expr='(kappa^2 H^2/(32 pi^2)) {... + (2/3) H^2 a^2} i delta^4',
                         H4a2=R(1, 32)/pi**2*R(2, 3)),
    'eq116_120': dict(src='GMPW (116), (119), (120), pp. 20-21',
                      expr="d^2 phi~ - int d^4x' M~^2 phi~' = J~;  M~^2 = M~^2_{++} + M~^2_{+-};  "
                           "J~ = 0 => phi~ = {e^{-ik eta} + kappa^2 u1(eta,k) + O(kappa^4)} e^{ik.x}"),
    'conclusion_p21_p22': dict(src='GMPW pp. 21-22',
                               text='the finite part of delta (114) is expected to remove any secular enhancement of '
                                    'u1; stated, not computed, in GMPW'),
}

# --------------------------------------------------------------------- the audit's corrected result (fixed)
AUDIT = {
    # nonlocal kernel at x != x' (T27 corrected output (5); ledger outputs.T27; code/T27)
    'kernel_T27_5': dict(src='T27 corrected output (5)',
                         expr='-(2 kappa^2/pi^4)[H^2/Dx^6 + 1/(aa\' Dx^8) + (15/4) H^2 Deta^2/Dx^8]'),
    # booking-independent pairing of the constant late-time source (c3 = 0), units u~0 H^4/(4pi)^2
    # (T31 (4), T32 (4); docs/12 'What is physical'; G12a; G10b)
    'pairing': dict(src='T31 (4), T32, G10b, G12a', four_point=2, kinetic=0, cross=-R(5, 3), cc_cc=R(1, 3)),
    'S_tot': dict(src='T32 corrected output; G12a A5', expr='(4 pi)^2 c3 + 2/3'),
    # the same pairing per sector in the representation II' canonical + III' canonical (= R3) + I' V5:
    # table constant (54) + paired local finite d3 (units u~0 H^4/(4pi)^2)  (T33 derived_corrected output (2), T31 (4), G09 C6)
    'pairing_detail': dict(src="T33 expected_output/derived_corrected_N8.txt part (2); T31 (4); G09 (C6)",
                           local_d3={'II': -R(5, 2), 'III': -R(5, 3), 'I': -R(47, 20)},
                           sector_total={'II': 0, 'III': -R(5, 3), 'I': R(1, 3)}),
    # the ledger's late-time result (FINDINGS section 8.2)
    'result': dict(src='FINDINGS section 8.2; T32, T33, G12',
                   u_tilde='u~ -> (1/sqrt(2k)){1 + (kappa^2 H^2/(2^4 pi^2))(16 pi^2 c3 + 2/3) ln a} + C(k) + falling',
                   u_CC='u_CC -> (1/sqrt(2k)){1/a + (G H^2/pi)(16 pi^2 c3 + 2/3) ln(a)/a + O(G H^2/a)}'),
    # T33: flat-representation nonlocal source exact in k; c2(k) = lim a^2 R_nl, c2(0) = -7
    'T33_c2_k0': dict(src='T33 flat_rep.py; G12b B4', value=-7),
    # T33 (first draft, printed inputs I-III): k-dependent leading growth coefficients of the source
    'T33_printed_growth': dict(src='T33 notes and check_leading_closed_form.py (docstring and part (e))',
                               A='-F(k)/40', B='(1723/80) F(k) + h(k)/40',
                               F='Si(2k)/(2k) + i[gamma + ln 2k - Ci(2k)]/(2k)',
                               h='sum_{n,m} (i^n/n!)((-1)^m/(2m+1)!) k^(n+2m) [1/(p+1)^2 + 2 O_m/(p+1)], p = n+2m, '
                                 'O_m = sum_{j<=m} 1/(2j+1)'),
}


def summary():
    print('Paper C (printed):')
    for kk, v in PAPER_C.items():
        print('  ', kk, v if not isinstance(v, dict) else {x: y for x, y in v.items() if x != 'terms'})
    print('GMPW:')
    for kk, v in GMPW.items():
        print('  ', kk, v.get('src'), v.get('expr', ''))
    print('audit:')
    for kk, v in AUDIT.items():
        print('  ', kk, v)


if __name__ == '__main__':
    summary()
