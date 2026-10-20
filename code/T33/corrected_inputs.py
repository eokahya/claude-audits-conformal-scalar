"""corrected_inputs.py -- T33 sequential pass: the CORRECTED inputs of T33 and the ledger entries behind them.

Purpose
    The first draft of T33 used the printed Paper C Tables I-III (printed_inputs.py).  In the sequential
    pass every input of T33 that an earlier task corrected is replaced by OUR corrected value.  This file
    lists those ledger entries and holds the corrected inputs as sympy objects, in the row format of
    kexp_cc.py / derived.py.  Nothing here is a T33 target; the values are transcribed from the corrected
    outputs of the owner tasks (T12, T24, T26, T27, T29, T31, T32 -- as handed over in the ledger), and
    check_corrected_inputs.py re-checks every complete table pointwise against its closed form.

Ledger entries that touch a T33 input (sequential pass)
    T04-1, T08-1, T12      C Table I' (= corrected A Table IV) has ZERO nonlocal content at D = 4 (its 13 rows
                           are a null combination).  Weight in kappa^2 units -4 kt^2/kappa^2 = -1/36 (moot).
    T15-4, T16-10..12, T17-1..5, T24-1..6     C Table II' = T24's corrected Table VI (representation R, paper's
                           rows incl. nabla^2 rows; or canonical, no nabla^2 rows), per kappa^2.
    T18-1, T19-2..4, T20-3..4, T21-1..2, T22-1..3, T26-1..3   C Table III' = T26's corrected Table X (canonical;
                           R3; R2 = paper's row structure), per kappa kappa~; weight 1/12 in kappa^2 units
                           (T18-1, T28-5, T30-5, T31-8).
    T27 (5)                closed form of the complete nonlocal kernel at x != x', D = 4 (used by flat_rep.py).
    T29-1                  mode operator: d_t^2 + H d_t + k^2/a^2 (friction 1), not the printed 3 H d_t.
    T29-3, T29 (4)         local source per u0(eta): H^4 (Dc3 + 2/(4pi)^2) + (k^2 H^2/a^2)(8 Dc1 - Dc4); its only
                           non-falling part is k-independent (T29 hand-off to T33).
    T29-4                  SK rule: M^2_{+-} = -[nonlocal part]_{y -> y+-}, no local terms; M^2_ret = i[T(y++) - T(y+-)].
    T30-6                  under (54) Box/H^2 -> Dop = -(a^2 d_a^2 + 4 a d_a); with full k it is (47) incl. -k^2/a^2.
    T31 (4), T32 (5)       pairing of the table constants with the local d3: regulated constant source
                           S_tot = (4pi)^2 c3 + 2/3 (units u0 H^4/(4pi)^2), booking independent.
    T09-2                  not used here directly (enters T12/T24/T26 tables).
    T24-5                  Table II row 11 operator is (aa')^2 Lap Box^2/H^2 (it is a row of T24's representation R).

Contents
    NU                    weights of Tables I', II', III' in kappa^2 units (D = 4).
    TABLES_CORR           {'I': {'V5','V5b'}, 'II': {'R','canonical'}, 'III': {'canonical','R3','R2'}}:
                          rows (label, monomials, n_box, n_lap, coeffs, lnaa_coeffs) as in printed_inputs.py;
                          coeffs keys 'lnx/x' (= ln x/x), '1/x', 'lnx' (= ln x), '1/x2' (= 1/x^2).
    TABLE_RAW             the same rows in the struct notation of T31 (for check_corrected_inputs.py).
    KERNEL_POLY           the complete corrected nonlocal kernel in conformal coordinates (from T27 (5)):
                          -iM~^2_nl = -(kappa^2 H^2/(4pi)^4) [c3 / Dx^6 + c4p eta eta'/Dx^8 + c4d Deta^2/Dx^8],
                          per sector (kinetic, cross with weight 1/12) and total.
    LOCAL_D3, LOCAL_4PT_D3, S_TOT_C3_0    pairing constants (T31 (4), T32 (5)).
    FRICTION              {'derived': 1, 'printed': 3}.
Expected result: no output when imported; running it prints the corrected inputs.
Runtime: < 1 s.
"""
import sympy as sp

R = sp.Rational

SOURCE = {
    'TABLE_I': 'T12 corrected outputs (3): corrected Table IV, booking V5 (and V5b), units kt^2 H^4/(4pi)^4; '
               'transcribed via T31 corrected_inputs.py',
    'TABLE_II': 'T24 corrected outputs (2) (representation R) and (4) (canonical), units kappa^2 H^4/(4pi)^4',
    'TABLE_III': 'T26 corrected outputs (2) (canonical), (3) (R3), (4) (R2), units kappa kappa~ H^4/(4pi)^4',
    'KERNEL': 'T27 corrected output (5); T24 (1) (kinetic); T26 (1) (cross)',
    'LOCAL': 'T31 corrected outputs (4); T32 corrected outputs (4)-(5); T29 (4); T03 (2)',
}

# weights in kappa^2 units at D = 4 (T04-1/T11-5: -4 kt^2 = -1/36; T18-1/T28-5: kappa kappa~ = 1/12)
NU = {'I': R(-1, 36), 'II': R(1), 'III': R(1, 12)}

AA3 = [(3, 3)]
AA2S = [(4, 2), (2, 4)]
AA2 = [(2, 2)]
AA1S = [(3, 1), (1, 3)]
AA1 = [(1, 1)]
STRUCT = {'33': AA3, '22': AA2S, '2': AA2, '1s': AA1S, '1': AA1}
FKEY = {'L': 'lnx/x', 'W': '1/x', 'l': 'lnx', 'W2': '1/x2'}


def _r(label, struct, nbox, nlap, **coef):
    return (label, struct, nbox, nlap, {k: sp.sympify(v) for k, v in coef.items() if v != 0})


TABLE_RAW = {
    'I': {
        'V5': [
            _r("(aa')^3 Box^3/H^2", '33', 3, 0, L=R(9, 5)),
            _r("(aa')^3 Box^2", '33', 2, 0, L=9, W=R(-21, 5)),
            _r("(aa')^3 H^2 Box", '33', 1, 0, L=R(-243, 5), W=R(243, 5)),
            _r("(aa')^3 H^4", '33', 0, 0, L=R(234, 5), W=R(-537, 5)),
            _r("(aa')^2(a^2+a'^2) Box^3/H^2", '22', 3, 0, L=R(-9, 10)),
            _r("(aa')^2(a^2+a'^2) Box^2", '22', 2, 0, L=R(-99, 10), W=R(-9, 10)),
            _r("(aa')^2(a^2+a'^2) H^2 Box", '22', 1, 0, L=R(162, 5), W=R(-237, 10)),
            _r("(aa')^2(a^2+a'^2) H^4", '22', 0, 0, L=-18, W=33),
            _r("(aa')^2 H^2 Lap", '2', 0, 1, L=R(-32, 5), W=R(-234, 5), l=72),
            _r("(aa')^2 Lap Box", '2', 1, 1, L=R(16, 5)),
            _r("(aa')(a^2+a'^2) H^2 Lap", '1s', 0, 1, L=-4, W=-2),
            _r("(aa')(a^2+a'^2) Lap Box", '1s', 1, 1, L=2, W=2),
            _r("(aa') Lap^2", '1', 0, 2, l=-8),
        ],
        'V5b': [
            _r("(aa')^3 Box^3/H^2", '33', 3, 0, L=R(-11, 5)),
            _r("(aa')^3 Box^2", '33', 2, 0, L=1, W=R(-41, 5)),
            _r("(aa')^3 H^2 Box", '33', 1, 0, L=R(397, 5), W=R(163, 5)),
            _r("(aa')^3 H^4", '33', 0, 0, L=R(-726, 5), W=R(-57, 5)),
            _r("(aa')^2(a^2+a'^2) Box^3/H^2", '22', 3, 0, L=R(11, 10)),
            _r("(aa')^2(a^2+a'^2) Box^2", '22', 2, 0, L=R(61, 10), W=R(11, 10)),
            _r("(aa')^2(a^2+a'^2) H^2 Box", '22', 1, 0, L=R(-278, 5), W=R(-37, 10)),
            _r("(aa')^2(a^2+a'^2) H^4", '22', 0, 0, L=78, W=-15),
            _r("(aa')^2 H^2 Lap", '2', 0, 1, L=R(128, 5), W=R(166, 5), l=72),
            _r("(aa')^2 Lap Box", '2', 1, 1, L=R(-64, 5)),
            _r("(aa')(a^2+a'^2) H^2 Lap", '1s', 0, 1, L=-4, W=-2),
            _r("(aa')(a^2+a'^2) Lap Box", '1s', 1, 1, L=2, W=2),
            _r("(aa') Lap^2", '1', 0, 2, l=-8),
        ],
    },
    'II': {
        'R': [
            _r("(aa')^3 Box^3/H^2", '33', 3, 0, L=R(1, 3)),
            _r("(aa')^3 Box^2", '33', 2, 0, L=R(-28, 3), W=R(-35, 3)),
            _r("(aa')^3 H^2 Box", '33', 1, 0, L=R(209, 6), W=R(-8, 3)),
            _r("(aa')^3 H^4", '33', 0, 0, L=-35, W=R(107, 2)),
            _r("(aa')^2(a^2+a'^2) Box^3/H^2", '22', 3, 0, L=R(-1, 6)),
            _r("(aa')^2(a^2+a'^2) Box^2", '22', 2, 0, L=R(17, 12), W=R(-1, 6)),
            _r("(aa')^2(a^2+a'^2) H^2 Box", '22', 1, 0, L=R(-11, 3), W=R(-23, 12)),
            _r("(aa')^2(a^2+a'^2) H^4", '22', 0, 0, L=3, W=R(9, 2)),
            _r("(aa')^2 H^2 Lap", '2', 0, 1, L=R(16, 3), W=R(25, 3)),
            _r("(aa')^2 Lap Box", '2', 1, 1, L=R(-10, 3), W=R(1, 3)),
            _r("(aa')^2 Lap Box^2/H^2", '2', 2, 1, L=R(1, 3)),
            _r("(aa')(a^2+a'^2) H^2 Lap", '1s', 0, 1, L=R(-26, 3), W=R(-55, 3)),
            _r("(aa')(a^2+a'^2) Lap Box", '1s', 1, 1, L=R(14, 3), W=R(49, 6), l=6),
            _r("(aa')(a^2+a'^2) Lap Box^2/H^2", '1s', 2, 1, L=R(-1, 6)),
            _r("(aa') Lap^2", '1', 0, 2, W=R(-2, 3), l=-16),
        ],
        'canonical': [
            _r("(aa')^3 Box^3/H^2", '33', 3, 0, L=R(-5, 4)),
            _r("(aa')^3 Box^2", '33', 2, 0, L=8, W=R(-5, 4)),
            _r("(aa')^3 H^2 Box", '33', 1, 0, L=-17, W=R(11, 2)),
            _r("(aa')^3 H^4", '33', 0, 0, L=12, W=-6),
            _r("(aa')^2(a^2+a'^2) Box^3/H^2", '22', 3, 0, L=R(5, 8)),
            _r("(aa')^2(a^2+a'^2) Box^2", '22', 2, 0, L=R(-5, 2), W=R(5, 8)),
            _r("(aa')^2(a^2+a'^2) H^2 Box", '22', 1, 0, L=R(5, 2), W=R(-5, 4)),
        ],
    },
    'III': {
        'canonical': [
            _r("(aa')^3 Box^3/H^2", '33', 3, 0, L=2),
            _r("(aa')^3 Box^2", '33', 2, 0, L=4, W=2),
            _r("(aa')^3 H^2 Box", '33', 1, 0, L=-40, W=8),
            _r("(aa')^3 H^4", '33', 0, 0, L=48, W=-24),
        ],
        'R3': [
            _r("(aa')^3 Box^3/H^2", '33', 3, 0, L=2),
            _r("(aa')^3 Box^2", '33', 2, 0, L=4, W=2),
            _r("(aa')^3 H^2 Box", '33', 1, 0, L=-16, W=8),
            _r("(aa')^3 H^4", '33', 0, 0, W2=24),
            _r("(aa')^2(a^2+a'^2) H^2 Box", '22', 1, 0, L=-12),
            _r("(aa')^2(a^2+a'^2) H^4", '22', 0, 0, L=24, W=-12, W2=-12),
        ],
        'R2': [
            _r("(aa')^3 Box^4/H^4", '33', 4, 0, L=R(-5, 36)),
            _r("(aa')^3 Box^3/H^2", '33', 3, 0, L=R(9, 2), W=R(-5, 36)),
            _r("(aa')^3 Box^2", '33', 2, 0, L=R(-113, 6), W=R(38, 9)),
            _r("(aa')^3 H^2 Box", '33', 1, 0, L=R(178, 9), W=R(1541, 18)),
            _r("(aa')^3 H^4", '33', 0, 0, L=2, W=-193, W2=-18),
            _r("(aa')^2(a^2+a'^2) Box^4/H^4", '22', 4, 0, L=R(5, 72)),
            _r("(aa')^2(a^2+a'^2) Box^3/H^2", '22', 3, 0, L=R(-5, 24), W=R(5, 72)),
            _r("(aa')^2(a^2+a'^2) Box^2", '22', 2, 0, L=6, W=R(-5, 72)),
            _r("(aa')^2(a^2+a'^2) H^2 Box", '22', 1, 0, L=R(-265, 18), W=R(211, 36)),
            _r("(aa')^2(a^2+a'^2) H^4", '22', 0, 0, L=6, W=-3, W2=9),
            _r("(aa')^2 H^2 Lap", '2', 0, 1, L=R(38, 3), W=23),
            _r("(aa')^2 Lap Box", '2', 1, 1, L=-7, W=R(1, 3)),
            _r("(aa')^2 Lap Box^2/H^2", '2', 2, 1, L=R(1, 3)),
            _r("(aa')(a^2+a'^2) H^2 Lap", '1s', 0, 1, L=R(-28, 3), W=R(14, 3)),
            _r("(aa')(a^2+a'^2) Lap Box", '1s', 1, 1, L=R(20, 3), W=-1),
            _r("(aa')(a^2+a'^2) Lap Box^2/H^2", '1s', 2, 1, L=-1),
            _r("(aa') Lap^2", '1', 0, 2, W=-4, l=R(-32, 3)),
        ],
    },
}


def to_engine_row(raw):
    """T31 struct notation -> kexp_cc row (label, monomials, n_box, n_lap, coeffs, lnaa_coeffs)"""
    lab, st, nb, nl, coef = raw
    return (lab, STRUCT[st], nb, nl, {FKEY[k]: v for k, v in coef.items()}, {})


TABLES_CORR = {t: {rep: [to_engine_row(r) for r in rows] for rep, rows in reps.items()}
               for t, reps in TABLE_RAW.items()}

# primary representation of each table (paired with the local d3 of the owner tasks, T31 (4))
PRIMARY = {'I': 'V5', 'II': 'canonical', 'III': 'canonical'}

# ---------------------------------------------------------------------------------------------------
# complete corrected nonlocal kernel at x != x', D = 4, in conformal coordinates (H = 1 units of eta):
#   -iM~^2_nl = -(kappa^2 H^2/(4pi)^4) [ c3/Dx^6 + c4p eta eta'/Dx^8 + c4d Deta^2/Dx^8 ]   (kappa^2 units)
# derived from T27 (5) with y = aa' H^2 Dx^2, 1/(aa') = H^2 eta eta', (a - a')/(aa') = H (eta - eta'):
#   (aa')^3/y^3 = 1/(H^6 Dx^6), (aa')^3/y^4 = H^2 eta eta'/(H^8 Dx^8), (aa')^2(a-a')^2/y^4 = H^2 Deta^2/(H^8 Dx^8)
# kinetic (T24 (1)): 384 (aa')^3/y^3 + 1920 (aa')^2 (a-a')^2/y^4
# cross   (T26 (1), per kappa kappa~, times 1/12): 1536 [(aa')^3/y^3 + 4 (aa')^3/y^4]/12
# ---------------------------------------------------------------------------------------------------
KERNEL_POLY = {
    'kinetic': {'c3': R(384), 'c4p': R(0), 'c4d': R(1920)},
    'cross': {'c3': R(1536, 12), 'c4p': R(4*1536, 12), 'c4d': R(0)},
}
KERNEL_POLY['total'] = {k: KERNEL_POLY['kinetic'][k] + KERNEL_POLY['cross'][k] for k in ('c3', 'c4p', 'c4d')}

# ---------------------------------------------------------------------------------------------------
# pairing constants (B/C sign; units i kappa^2 H^4 a^2 delta^4/(16 pi^2) for the local d3; the
# constant source in units u0 H^4/(4pi)^2 equals d3).  T31 (4), T32 (4)-(5).
# ---------------------------------------------------------------------------------------------------
LOCAL_D3 = {('II', 'R'): R(265, 6), ('II', 'canonical'): R(-5, 2),
            ('III', 'canonical'): R(-5, 3), ('III', 'R3'): R(-5, 3), ('III', 'R2'): R(-917, 72),
            ('I', 'V5'): R(-47, 20), ('I', 'V5b'): R(337, 180)}
LOCAL_4PT_D3 = R(2)                 # T03 (2)
H3_HIDDEN = {'V5': R(161, 60), 'V5b': R(-277, 180)}   # T31 (4): S3 part of A's hidden local terms
S_TOT_C3_0 = R(2, 3)                # T32 (5): regulated constant source for c3 = 0
# T29 (4): local source per u0(eta) (units H^4 kappa^2):  H^4 (Dc3 + 2/(4pi)^2) + (k^2 H^2/a^2)(8 Dc1 - Dc4)

FRICTION = {'derived': R(1), 'printed': R(3)}   # T29-1: d_t^2 + f H d_t; printed (27) has f = 3


def default_inputs(NMAX=6):
    """dictionary consumed by derived.assemble_corrected()"""
    return {'tables': TABLES_CORR, 'weights': dict(NU), 'primary': dict(PRIMARY),
            'friction': dict(FRICTION), 'tree_mode': 'CC', 'NMAX': NMAX,
            'local_d3': dict(LOCAL_D3), 'local_4pt': LOCAL_4PT_D3, 'kernel': KERNEL_POLY}


if __name__ == '__main__':
    print("weights (kappa^2 units, D = 4):", NU)
    for t, reps in TABLES_CORR.items():
        for rep, rows in reps.items():
            print(f"Table {t}' [{rep}]  ({len(rows)} rows)")
            for (lab, mono, nb, nl, cf, cl) in rows:
                print(f"   {lab:34s} monomials={mono} n_box={nb} n_lap={nl}  {cf}")
    print("kernel in conformal coordinates:", KERNEL_POLY)
    print("local d3 pairing constants:", LOCAL_D3, " 4-point:", LOCAL_4PT_D3, " S_tot(c3=0):", S_TOT_C3_0)
