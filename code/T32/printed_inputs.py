"""printed_inputs.py -- printed inputs and printed targets of task T32, as sympy objects.

Task T32: Paper C, nonlocal late-time correction (56), physical mode function (58),
MMC comparison (59), Erratum items 2 and 5.

Sources (all read from 200-400 dpi renders made for this task):
  Paper C = S. Boran, E. O. Kahya, S. Park, arXiv:1708.01831v3 (arXiv stamp 10 Jul 2018,
            PDF dated July 12, 2018) = Phys. Rev. D 96, 105003 (2017).
  Erratum = Phys. Rev. D 98, 029903(E) (2018), received 10 July 2018.
  The 2017 PRD print was not available; every value below is the arXiv-v3 value.

Dictionaries
  INPUTS            the printed equations the derivation may use (allowed by the task plan).
  CONSISTENCY_DATA  printed rows of Tables VIII-X (same tables as the allowed Totals) and the
                    printed Table V/VII entries; used ONLY for input-consistency checks and for
                    the non-authoritative input variant 'D' (owners: T31 for VIII-X, T30 for V/VII).
  PRINTED_TARGETS   printed values compared with at the end; NEVER used in the derivation.

Conventions: a = scale factor, La = ln(a), H = Hubble rate, units of the Totals:
u~(0,k) H^4/(4 pi)^2 (column header of Tables VIII-X).

Sequential pass: our corrected inputs (from the corrections ledger) are in corrected_inputs.py;
this file keeps the printed values only.

Run `python3 printed_inputs.py` to print everything (runtime < 1 s).
"""
import sympy as sp

R = sp.Rational
a, La, H, k, G, kap2 = sp.symbols('a L_a H k G kappa2', positive=True)
D = sp.Symbol('D', positive=True)
dc4 = sp.Symbol('Delta_c4', real=True)
pi = sp.pi

# --------------------------------------------------------------------------- inputs
INPUTS = {
    # Totals of the result tables: coefficients (of a*ln a, of a), units u~(0,k) H^4/(4pi)^2.
    'Totals': dict(
        src='C Tables VIII (p. 14), IX (p. 14), X (p. 15), row "Total"; v3; captions with (4pi)^4 '
            '(= Erratum item 4), column header "Coefficient of u~(0,k) x H^4/(4pi)^2"',
        VIII=(R(-1, 40), R(9, 80)),
        IX=(R(-2, 3), R(51, 2)),
        X=(R(-352), R(1834)),
    ),
    'caption': dict(
        src='C Tables VIII-X captions, pp. 14-15',
        expr="-(u~(0,k)/a^2) (i H^8/(4pi)^4) int d^4x' (Ext. opr) x [f(y++/4) - f(y+-/4)]"),
    'C27': dict(
        src='C (27), p. 5',
        expr="[d_t^2 + 3H d_t + k^2/a^2] u~1(t,k) = -(1/a^2) int_{eta_i}^0 d eta' u~0(eta',k) "
             "int d^3x' M1^2(x;x') exp(i k.(x'-x)),   t = -ln(-H eta)/H",
        friction=sp.Integer(3)),                       # printed coefficient of H d_t
    # printed late-time rules (28)-(33): source -> particular solution (without 'Constant');
    # here written for H = 1 (each solution carries 1/H^2).
    'C28_33': dict(
        src='C (28)-(33), p. 5',
        rules={'a': a/4,                                # (28)
               '1': La/3,                               # (29)
               '1/a': -1/(2*a),                         # (30)
               'a ln a': a*La/4 - a/4,                  # (31)
               'ln a': La**2/6 - La/9,                  # (32)
               'ln a/a': -La/(2*a) - 1/(4*a)}),         # (33)
    'C44': dict(
        src='C (44), p. 6 (not changed by the Erratum)',
        expr="u~_local = u~0 + kappa^2 u~1local ~ (1/sqrt(2k)) {1 - kappa^2 H^2/(2^4 pi^2) (Dc4 - 3/4) ln a}",
        # coefficient of ln(a) in kappa^2 u~1local/u~0(0,k), in units kappa^2 H^2/pi^2:
        ell=-(dc4 - R(3, 4))/16),
    'C57': dict(src='C (57), p. 8', expr="phi = phi~/a,  u = u~/a"),
    'C7': dict(src='C (7), p. 2', expr="g~ = Omega^-2 g,  phi~ = Omega^((D-2)/2) phi;  Omega = a  (8)"),
    'C3': dict(src='C (3), p. 2', expr="kappa^2 = 16 pi G", kappa2=16*pi*G),
    'C26': dict(src='C (26), p. 4',
                expr="(-d_eta^2 - k^2) u~1(eta,k) = int d eta' u~0(eta',k) int d^3x' M1^2 exp(i k.(x'-x))"),
    'C23': dict(src='C (23), p. 4', expr="u~0(eta,k) = exp(-i k eta)/sqrt(2k)"),
    'C2': dict(src='C (2), p. 2', expr="a = -1/(H eta)"),
    'C20_21': dict(src='C (20)-(21), pp. 4',
                   expr="SK equation with M^2_{++} + M^2_{+-};  M^2_ret = sum_l kappa^(2l) M^2_l"),
    'C54': dict(src='C (54), p. 7 (adopted simplification, taken as given; owner T33)',
                expr="u~0(eta',k) exp(i k.(x'-x)) -> u~0(0,k)"),
    'C43': dict(src='C (43), p. 6',
                expr="-i M^2_ren = i kappa^2 a^2(...)delta^4 + Table I + Table II + Table III + ..."),
    'AppA_sentence': dict(
        src='C Appendix A, first sentence, p. 10 (= Erratum item 3); Tables I-III headers',
        expr="Table I: kappa~^2 = ((D-2)/(8(D-1)))^2 kappa^2;  Table II: kappa^2;  "
             "Table III: kappa~~^2 = ((D-2)/(8(D-1))) kappa^2",
        w_I=((D - 2)/(8*(D - 1)))**2, w_II=sp.Integer(1), w_III=(D - 2)/(8*(D - 1))),
    'B174_cross_factor': dict(
        src='B (165), (174), p. 28: "+ (8(D-1)/(D-2))^2 Table X" with B Table X header kappa~^2 H^4/(4pi)^4',
        w_cross=(8*(D - 1)/(D - 2))**2*((D - 2)/(8*(D - 1)))**2),
    'E1_prior': dict(
        src='prior audit (claude-audits-quantum-gravity), docs/10-complete-list-of-findings.md, '
            'item E1 = ch09 eq. (ch09-final); corrected KW08 late-time result for the MMC scalar',
        expr="Phi = u + kappa^2 Phi_1 -> u(0,k) {1 + kappa^2 H^2/(16 pi^2) [C~ + O(ln a/a^2)]},  "
             "C~ a constant (field-strength renormalization)",
        u_mmc_tree="u(eta,k) = H/sqrt(2k^3) (1 + i k eta) exp(-i k eta)"),
}

# --------------------------------------------------------------------------- consistency data
CONSISTENCY_DATA = {
    # rows 5-8 of Tables VIII-X: operator power N of Box/H^2, the printed f(x) = c1 ln x/x + c0/x
    # (column 1 = Table I/II/III rows 5-8), and the printed entry (coef of a ln a, coef of a).
    # Rows 1-4 ((aa')^3 operators) are printed as 0 in all three tables.
    'rows': dict(
        src='C Tables VIII (p. 14), IX (p. 14), X (p. 15), rows 5-8',
        VIII=[(3, (R(-9, 10), 0), (R(1, 20), R(-9, 40))),
              (2, (R(-99, 10), R(-9, 10)), (R(11, 40), R(-43, 40))),
              (1, (36, R(-51, 2)), (R(-101, 24), R(101, 48))),
              (0, (R(-108, 5), R(174, 5)), (R(3, 20), R(-83, 120)))],
        IX=[(3, (R(-1, 6), 0), (R(4, 3), -6)),
            (2, (R(7, 6), R(-1, 6)), (R(-14, 3), R(58, 3))),
            (1, (R(1, 3), R(5, 6)), (R(-4, 3), R(26, 3))),
            (0, (-4, R(-7, 2)), (4, R(-34, 4)))],
        X=[(3, (1, 0), (-8, 36)),
           (2, (-28, 1), (112, -452)),
           (1, (178, -26), (-712, 2952)),
           (0, (-252, -66), (128, -702))],
    ),
    'TableV': dict(src='C Table V (K=2), p. 12 (owner T30)',
                   S2={'1/x': -1/a, 'ln x/x': -La/a + 3/a}),
    'TableVII': dict(src='C Table VII (K=4), p. 13 (owner T30)',
                     S4={'1/x': R(-1, 2), 'ln x/x': R(3, 4)}),
    'C47': dict(src='C (47), p. 7 (k^2 term dropped at late times)',
                expr="Box/H^2 -> -[a^2 d_a^2 + 4 a d_a]"),
}

# --------------------------------------------------------------------------- printed targets
PRINTED_TARGETS = {
    # (56) written as  u~ ~ (1/sqrt(2k)) {1 - (kappa^2 H^2/pi^2) [X1 a ln a + X2 a]}
    'C56': dict(src='C (56), p. 8; identical to Erratum (6)',
                outer_sign=-1, X1=-R(3603, 2**9*15), X2=R(50033, 2**10*15)),
    # (58) written as  u_CC ~ (1/sqrt(2k)) {1/a + G H^2 [c1 ln a - c2 - c3 (Dc4 - 3/4) ln(a)/a] + O(G^2H^4)}
    'C58': dict(src='C (58), p. 8; identical to Erratum (7)',
                c1=R(3603, 2**5*15)/pi, c2=R(50033, 2**6*15)/pi, c3=sp.Integer(1)),
    'C59': dict(src='C (59), p. 8', expr="u_MMC ~ (1/sqrt(2k)) {H/k + O(G^2 H^4)}",
                leading=H/k, remainder_order='G^2 H^4'),
    'E6': dict(src='Erratum (6), p. 1', outer_sign=-1, X1=-R(3603, 2**9*15), X2=R(50033, 2**10*15)),
    'E7': dict(src='Erratum (7), p. 1', c1=R(3603, 2**5*15)/pi, c2=R(50033, 2**6*15)/pi, c3=sp.Integer(1)),
    'E_item2_reason': dict(src='Erratum, p. 1',
                           text="numerical factors in (56), (58) 'are affected by these changes in "
                                "Eqs. (35-39)' (the d_i)"),
    'E_item5': dict(src='Erratum, p. 2; C Acknowledgements, p. 8',
                    text="ITU-BAP project 39955 acknowledgment (S.B. and E.O.K.)", present_in_v3=True),
    'claims': dict(src='C pp. 1, 8',
                   text=["abstract: secular growth proportional to ln(a) at late times",
                         "after (56): u~1nonlocal grows like a ln a and dominates the local ln a of (44); "
                         "Delta c4 negligible at late times",
                         "after (58): tree CC mode redshifts, one-loop mode gains a secular growth",
                         "Discussion: perturbation theory breaks down once the secular factor ln(a) "
                         "overcomes the smallness of G H^2"]),
}


def show():
    print('INPUTS')
    for kk, v in INPUTS.items():
        print(f'  {kk:18s} [{v["src"]}]')
        for kk2, v2 in v.items():
            if kk2 != 'src':
                print(f'      {kk2}: {v2}')
    print('CONSISTENCY_DATA')
    for kk, v in CONSISTENCY_DATA.items():
        print(f'  {kk:18s} [{v["src"]}]')
        for kk2, v2 in v.items():
            if kk2 != 'src':
                print(f'      {kk2}: {v2}')
    print('PRINTED_TARGETS (never used as input)')
    for kk, v in PRINTED_TARGETS.items():
        print(f'  {kk:18s} [{v["src"]}]')
        for kk2, v2 in v.items():
            if kk2 != 'src':
                print(f'      {kk2}: {v2}')
    # D = 4 values of the weights
    print('weights at D=4: Table I', INPUTS['AppA_sentence']['w_I'].subs(D, 4),
          ' Table III', INPUTS['AppA_sentence']['w_III'].subs(D, 4),
          ' B (174) cross factor', sp.simplify(INPUTS['B174_cross_factor']['w_cross']))


if __name__ == '__main__':
    show()
