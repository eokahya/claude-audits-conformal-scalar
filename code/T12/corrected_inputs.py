"""corrected_inputs.py -- the LEDGER-CORRECTED inputs of task T12 (sequential pass).

Paper A = S. Boran, E. O. Kahya, S. Park, arXiv:1409.7753v2.  The printed inputs are in printed_inputs.py; this
file starts from them and applies the corrections established by earlier tasks of the audit (the "ledger").
Every changed value is listed below with the ledger item that established it.  No T12 target (Table IV,
(120)-(122), (129)) is used here.

Ledger items used
  T09-2  nonlocal part of (114):  (1/y)^D = (1/(2D(D-1))) (Box/H^2) (1/y)^(D-1) applied to (113), i.e.
           -4^-D { (1/12) B^3 L - B^2 [L/3 - Z/12] + B [L/3 - Z/6] },  B = Box/H^2, L = (4/y) ln(y/4), Z = 4/y.
         (NL114_CORRECTED; derived.py checks that it equals the recomposed form.)
  T09-1  local part of (114): Box^2/H^4 (record only; local parts are T11's).
  T07-1 / T08  Table XVI Total (eps1): (1/y)^(D-2) coefficient (D^4-12D^3+4D^2+24D-32)/(64(D^2-1)) U and
         D=4 coefficient of 1/y equal to -21/32 H^4/pi^4 (printed: (D^4+12D^3-24D^2-20D+16)/(64(D^2-1)) and +27/32).
         All other Totals of Tables IX-XIX are confirmed by T08 (booking 'V5').
  T08-1  non-analytic D=4 terms dropped from the Totals: f_eps1 contains +(9/32)(H^4/pi^4) ln y and f_zeta contains
         -(1/32)(H^4/pi^4) ln y (EXTRA_D4).  No other f_X has a non-analytic term beyond its Total.
  T04-1  -iM~^2_3pt = -4 kappa~^2 (aa')^(D/2-1) sum_X X f_X  (printed (91): -kappa~^2).  MULT_BRACKET = -4.
  T11-5  the Table IV entries are coefficients of the bracket (aa')^(D/2-1) sum_X X f_X (+ sign); in -iM~^2 they enter
         with -4 kappa~^2 H^4/(4 pi)^4 (printed (123)/(129): '+Table IV').
  T11    corrected local part of (123), A convention (-iM^2 ⊃ -i kappa^2 sum_j d_j S_j), units 1/(16 pi^2), D = 4,
         factor 4 included: d1 = d5 = 0, d2 = 7/20, d3 = 47/20, d4 = -17/90, d6 = (D-2) d2 = 7/10 (no poles).
  T11-4  no finite H^3 a d0 delta^4 term survives (printed: +9 i kappa^2/40 (H^3 a/16 pi^2) d0 delta^4).
  T10-3, T10-4  literal counterterm vertices: V[P1] = S1 + (D-2) S2 + 2(D-2) S5, V[P2] = S2 + (D-2) S6 = H^2 d^2 delta,
         V[P3] = S3, V[P4] = S4, with S1..S6 = a^2 Box^2, H^2 a^2 Box, H^4 a^2, H^2 Lap, H a d0 Box, H^3 a d0 on delta.
  T10-6  insertion sign: the counterterm vertices are ADDED to -iM~^2 (B, C, KW07); A's (128)-(129) need subtraction.
  T03    4-point term: 2 i kappa^2 (H^4 a^2/16 pi^2) delta^4, as printed (final line of (59)).
  T01-2c frame: everything is the rescaled-frame kernel M~^2 of phi~ = a^(D/2-1) phi; M^2_phys = (aa')^(D/2-1) M~^2.

Alternative booking (cross-check only)
  V5B_INPUTS: T08's equivalent booking 'V5b' of the T07-1 correction: Table XVI as printed, and the gamma1, gamma2
  Totals carry the correction instead (values from T08 check_totals.py, V5b).  At D=4 the V5b Totals are the image of
  the V5 change under the exact redundancy eps1[g] = gamma1[4(y-2) g'' + 2(D-1) g'] + gamma2[4 g''] (T07 output (3));
  check_06_attribution.py verifies this.

Run `python3 corrected_inputs.py` to print the D=4 coefficients of the corrected Totals.
"""
import copy
import sympy as sp
import printed_inputs as PI

D, H, y = PI.D, PI.H, PI.y
R = sp.Rational
K1, K0, U4 = PI.K1, PI.K0, PI.U4
FD = PI.FD
g_y, o_y = PI.g_y, PI.o_y

# ---------------------------------------------------------------------------------------------
# Booking V5 (our corrected inputs)
# ---------------------------------------------------------------------------------------------
TOTALS_V5 = copy.deepcopy(PI.TOTALS)
TOTALS_V5['eps1'] = dict(p0=0, p1=0,
                         p2=(D**4 - 12*D**3 + 4*D**2 + 24*D - 32)*K1/(64*(D**2 - 1)),
                         inv=-R(21, 32)*U4,
                         src='Table XVI Total corrected (T07-1, re-derived by T08, booking V5)')

# T08-1: non-analytic finite D=4 terms that are not part of the printed Totals (units: same as the Totals)
EXTRA_D4 = {'eps1': {'lny': R(9, 32)*U4},
            'zeta': {'lny': -R(1, 32)*U4}}

# T09-2: corrected nonlocal part of (114), representation {n: h_n(y)} = sum_n (Box/H^2)^n h_n(y)
NL114_CORRECTED = {3: -(1/FD)*R(1, 12)*g_y,
                   2: +(1/FD)*(R(1, 3)*g_y - R(1, 12)*o_y),
                   1: -(1/FD)*(R(1, 3)*g_y - R(1, 6)*o_y)}

CORRECTED_INPUTS = copy.deepcopy(PI.PRINTED_INPUTS)
CORRECTED_INPUTS.update(
    TOTALS=TOTALS_V5,
    EXTRA_D4=EXTRA_D4,
    NL114_CORRECTED=NL114_CORRECTED,
    LOC114_CORRECTED={2: 4/((D - 2)*(D - 1)*D), 1: -4/((D - 1)*D)},     # T09-1: (Box/H^2)^n, n = 2, 1
    MULT_BRACKET=-4,                     # T04-1 (with the sign of (91)): -iM~^2_3pt = -4 kt^2 (aa')^(D/2-1) sum X f_X
    TABLE_IV_FACTOR='-4 kappa~^2 H^4/(4 pi)^4',   # T04-1 + T11-5
    LOCAL_D_A_D4=dict(d1=0, d2=R(7, 20), d3=R(47, 20), d4=-R(17, 90), d5=0, d6=R(7, 10),
                      units='H^(D-4)/(4 pi)^(D/2) -> 1/(16 pi^2); A convention -iM^2 ⊃ -i kappa^2 sum d_j S_j',
                      src='T11 corrected outputs (3)'),
    D0_TERM_COEFF=0,                     # T11-4
    FOURPT_COEFF_KAPPA2=2,               # T03: 2 i kappa^2 (H^4 a^2/16 pi^2) delta^4
    INSERTION='added',                   # T10-6
    VERTICES_T10={'P1': {'S1': 1, 'S2': D - 2, 'S5': 2*(D - 2)},
                  'P2': {'S2': 1, 'S6': D - 2},
                  'P3': {'S3': 1}, 'P4': {'S4': 1}},
    BOOKING='V5',
)

# ---------------------------------------------------------------------------------------------
# Booking V5b (cross-check): Table XVI as printed; gamma1, gamma2 Totals corrected instead (T08, V5b)
# ---------------------------------------------------------------------------------------------
TOTALS_V5B = copy.deepcopy(PI.TOTALS)
TOTALS_V5B['gamma1'] = dict(
    p0=(D - 2)*(D - 1)*(D**3 + 78*D**2 - 56*D - 192)*K1/(32*(D + 1)),
    p1=(D - 2)*(D**5 + 61*D**4 - 360*D**3 + 460*D**2 + 320*D - 512)*K1/(256*(D + 1)),
    p2=(D**7 + 45*D**6 - 512*D**5 + 2916*D**4 - 11568*D**3 + 13536*D**2 + 9024*D - 14336)*K1/(4096*(D + 1)),
    inv=-R(27, 16)*U4, src='T08 check_totals.py, booking V5b')
TOTALS_V5B['gamma2'] = dict(
    p0=-(D - 2)*(D - 1)*(9*D**2 - 8*D - 24)*K1/(8*(D + 1)),
    p1=-(D - 2)*(11*D**4 - 48*D**3 + 59*D**2 + 28*D - 56)*K1/(64*(D + 1)),
    p2=-(13*D**7 - 125*D**6 + 662*D**5 - 2784*D**4 + 5948*D**3 - 2416*D**2 - 6704*D + 5568)*K1
       /(1024*(D - 2)*(D + 1)),
    inv=R(3, 16)*U4, src='T08 check_totals.py, booking V5b')
V5B_INPUTS = copy.deepcopy(CORRECTED_INPUTS)
V5B_INPUTS.update(TOTALS=TOTALS_V5B, BOOKING='V5b')


if __name__ == '__main__':
    print('T12 corrected inputs (ledger), D = 4 coefficients in units H^4/pi^4')
    for name, inp in (('V5 (corrected)', CORRECTED_INPUTS), ('V5b (cross-check)', V5B_INPUTS)):
        print(f'-- booking {name}')
        for X, t in inp['TOTALS'].items():
            vals = {k: sp.nsimplify(sp.simplify((t[k]/U4).subs(D, 4))) if t[k] != 0 else 0
                    for k in ('p0', 'p1', 'p2', 'inv')}
            ex = {k: v/U4 for k, v in inp['EXTRA_D4'].get(X, {}).items()}
            print(f"   {X:7s} {vals}" + (f"  + non-analytic {ex}" if ex else ''))
    print('NL114 corrected (T09-2):', NL114_CORRECTED)
