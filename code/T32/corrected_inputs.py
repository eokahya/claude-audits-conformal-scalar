"""corrected_inputs.py -- T32 sequential pass: OUR corrected inputs (from the corrections ledger), as sympy objects.

Task T32: Paper C, late-time mode function (56), physical mode function (58), MMC comparison (59),
Erratum items 2 and 5.  These are the inputs of T32 after the earlier tasks of the sequential pass.
They replace the printed inputs wherever a ledger entry changes them.  Nothing here is a T32 target.

Sources (corrected outputs of earlier tasks; ledger item numbers in brackets)
  T29 (C.27'), (3), (4), (6) [T29-1, T29-2, T29-3]: mode operator d_t^2 + H d_t + k^2/a^2 (friction c = 1),
      late-time rules for c = 1, corrected local source Q of (43') per u~0.
  T30 (1), (3) [T30-5, T30-6]: key integrals S_K[f] = -(i H^4/16 pi^2) int d eta' a'^K int d^3x' {f(y++/4)-f(y+-/4)}
      exact through a^-2 (H = 1, a(eta_i) = 1); the 1/x^2 pair rule; entry rule (55') = nu c a^(p-2) D^N S_K[f].
  T24 (2), (4): corrected kinetic Table VI' (= C Table II'), representation R and canonical (rows without Lap).
  T26 (2), (3), (4): corrected cross Table X' (= C Table III'), canonical, R3, R2 (rows without Lap).
  T31 (2)-(5): corrected Tables VIII'-X' (paper format: all Totals 0), complete late-time constants,
      pairing with the local d3, hidden A term h3.
  T28 (2), (6): corrected d_j (d3 has no pole), corrected (43').
  T23 (5), T25 (3)-(4), T11 (4): local d3 shares in the bookkeepings used for the pairing.
  T03: conformal 4-point term 2 i kappa^2 (H^4 a^2/16 pi^2) delta^4 (finite, c3 form).
  T08-1, T12: Table I' = 0 (A's CC-CC 3-point kernel has no nonlocal part at D = 4).
  Prior audit E1 (KW08 corrected late-time MMC result) for (59).

Units: table entries and constants in u~0(0,k) H^4/(4 pi)^2 (column unit of Tables VIII-X), weights nu included;
local d3 in units H^(D-4)/(4 pi)^(D/2) -> 1/(4 pi)^2 (B/C sign: -iM^2 contains +i kappa^2 d3 H^4 a^2 delta^4).

Run `python3 corrected_inputs.py` to print everything (runtime < 1 s).
"""
import sympy as sp

R = sp.Rational
a = sp.Symbol('a', positive=True)
L = sp.log(a)
pi = sp.pi

CORRECTED = {
    # ------------------------------------------------------------------ mode operator and rules (T29)
    'operator': dict(src='T29 corrected output (2), ledger T29-1: (C.27\') [d_t^2 + H d_t + k^2/a^2] u~1 = '
                         '-a^-2 int d eta\' u~0 int d^3x\' M~^2_1 e^{ik.(x\'-x)}', friction=sp.Integer(1)),
    'rules': dict(src='T29 corrected output (3): late-time particular solutions for c = 1 (H = 1)',
                  rules={'a': a/2, '1': L, '1/a': -L/a, 'a ln a': a*L/2 - R(3, 4)*a,
                         'ln a': L**2/2 - L, 'ln a/a': -L**2/(2*a) - L/a}),
    'local_source': dict(src='T29 corrected output (4) (from T28 (43\')): constant + falling local source per u~0, '
                             'Q = H^4 (Delta c3 + 2/(4 pi)^2) + (k^2 H^2/a^2)(8 Delta c1 - Delta c4); Delta c2 drops out',
                         four_point=sp.Integer(2)),             # T03: units H^4/(4 pi)^2
    # ------------------------------------------------------------------ key integrals (T30)
    'S_K': dict(src='T30 corrected output (1): exact through a^-2 (H = 1, a(eta_i) = 1); W = 1/x, Lx = ln x/x',
                S={2: {'W': -1/a + (L + 1)/a**2, 'Lx': -L/a + 3/a + (L**2/2 - 1 - pi**2/3)/a**2},
                   3: {'W': -L/a + 1/a - 1/a**2,
                       'Lx': -L**2/(2*a) + 2*L/a - 3/a + pi**2/(3*a) - (L + 1)/a**2},
                   4: {'W': -R(1, 2) + 1/a - 1/(2*a**2), 'Lx': R(3, 4) + (L - 1)/a - (L/2 + R(1, 4))/a**2}}),
    'W2_pair': dict(src='T30 corrected output (3), T31 (1): c (aa\')^2 (a-a\')^2 H^4/x^2 -> -2 c (ln a - 1 + 1/a)',
                    rule=lambda c: -2*c*(L - 1 + 1/a)),
    # ------------------------------------------------------------------ corrected nonlocal tables (rows without Lap;
    # Lap rows give exactly 0 under (54)).  Row = (structure, N, coef of ln x/x, coef of 1/x);
    # structure 'p3' = (aa')^3 -> (p,K) = (3,3);  's' = (aa')^2(a^2+a'^2) -> (4,2)+(2,4).
    'tables': dict(
        src='T24 (2), (4) (kinetic, per kappa^2, nu = 1); T26 (2), (3), (4) (cross, per kappa kappa~, nu = 1/12)',
        kin_R=dict(nu=sp.Integer(1), W2=0, rows=[('p3', 3, R(1, 3), 0), ('p3', 2, R(-28, 3), R(-35, 3)),
                                                ('p3', 1, R(209, 6), R(-8, 3)), ('p3', 0, -35, R(107, 2)),
                                                ('s', 3, R(-1, 6), 0), ('s', 2, R(17, 12), R(-1, 6)),
                                                ('s', 1, R(-11, 3), R(-23, 12)), ('s', 0, 3, R(9, 2))]),
        kin_can=dict(nu=sp.Integer(1), W2=0, rows=[('p3', 3, R(-5, 4), 0), ('p3', 2, 8, R(-5, 4)),
                                                  ('p3', 1, -17, R(11, 2)), ('p3', 0, 12, -6),
                                                  ('s', 3, R(5, 8), 0), ('s', 2, R(-5, 2), R(5, 8)),
                                                  ('s', 1, R(5, 2), R(-5, 4))]),
        cross_can=dict(nu=R(1, 12), W2=0, rows=[('p3', 3, 2, 0), ('p3', 2, 4, 2), ('p3', 1, -40, 8), ('p3', 0, 48, -24)]),
        cross_R3=dict(nu=R(1, 12), W2=-12, rows=[('p3', 3, 2, 0), ('p3', 2, 4, 2), ('p3', 1, -16, 8),
                                                 ('s', 1, -12, 0), ('s', 0, 24, -12)]),
        cross_R2=dict(nu=R(1, 12), W2=9, rows=[('p3', 4, R(-5, 36), 0), ('p3', 3, R(9, 2), R(-5, 36)),
                                               ('p3', 2, R(-113, 6), R(38, 9)), ('p3', 1, R(178, 9), R(1541, 18)),
                                               ('p3', 0, 2, -193), ('s', 4, R(5, 72), 0), ('s', 3, R(-5, 24), R(5, 72)),
                                               ('s', 2, 6, R(-5, 72)), ('s', 1, R(-265, 18), R(211, 36)),
                                               ('s', 0, 6, -3)]),
    ),
    # ------------------------------------------------------------------ T31: corrected Totals and constants
    'totals_paper_format': dict(src='T31 corrected output (2): Tables VIII\', IX\', X\' in the paper format a[A ln a + B]',
                                VIII=(0, 0), IX=(0, 0), X=(0, 0)),
    'latetime_constants_T31': dict(src='T31 corrected output (3) (exact through O(a^-2); nu included)',
                                   kin_R=R(-265, 6), kin_can=R(5, 2), cross_can=0, cross_R3=0, cross_R2=R(797, 72),
                                   falling=dict(kin=R(-9), cross=R(2))),     # coefficients of 1/a^2
    'pairing': dict(src='T31 corrected output (4); local d3 from T23 (5), T25 (3)-(4), T11 (4); h3 from T12 rows',
                    kinetic=dict(d3=R(265, 6), table=R(-265, 6)),               # bookkeeping (L) + rep R
                    cross_R2=dict(d3=R(-917, 72), table=R(797, 72)),
                    cross_R3=dict(d3=R(-5, 3), table=0),
                    A_V5=dict(d3=R(-47, 20), table=R(161, 60)),
                    A_V5b=dict(d3=R(337, 180), table=R(-277, 180)),
                    four_point=sp.Integer(2)),
    'd3_total_T28': dict(src='T28 corrected output (2): d3 = [residue 0; finite 803/20; gamma 0] (R3 cross + A V5 + kinetic (L))',
                         residue=0, finite=R(803, 20)),
    'TableI': dict(src='T08-1, T12, T28 (7): Table I\' = 0 (no nonlocal CC-CC part at D = 4)', value=0),
    'E1_prior': dict(src='prior audit E1 (claude-audits-quantum-gravity, ch09): corrected KW08 MMC late-time result',
                     expr='Phi -> u(0,k){1 + (kappa^2 H^2/16 pi^2)[C~ + O(ln a/a^2)]}, u(0,k) = H/sqrt(2k^3)'),
}


def show():
    for kk, v in CORRECTED.items():
        print(f'{kk:24s} [{v["src"]}]')
        for kk2, v2 in v.items():
            if kk2 == 'src' or callable(v2):
                continue
            print(f'      {kk2}: {v2}')


if __name__ == '__main__':
    show()
