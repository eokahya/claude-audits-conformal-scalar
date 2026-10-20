"""corrected_inputs.py -- T31 sequential pass: the CORRECTED inputs of T31 and the ledger entries behind them.

Purpose
    The first draft of T31 used the printed Paper C Tables I-III (printed_inputs.py).  In the sequential
    pass every input of T31 that an earlier task corrected is replaced by OUR corrected value.  This file
    lists those ledger entries and holds the corrected inputs as sympy objects.  Nothing here is a T31
    target and nothing is derived in this file; the values are transcribed from the expected outputs of
    the owner tasks (file and section given for each block) and re-checked pointwise in
    check_corrected_inputs.py.

Ledger entries that touch a T31 input (sequential pass)
    T04-1, T11-5, T12 (5)  multiplier of Table I (= A Table IV) in -iM~^2 is -4 kt^2 H^4/(4pi)^4, i.e. the
                           weight in kappa^2 units is nu_I = -4 kt^2/kappa^2 = -1/36 at D = 4 (printed headers
                           imply +1/144).  Moot: Table I' = 0.
    T08-1, T12 (3)-(4),(8) the correct CC-CC nonlocal kernel at D = 4 is ZERO; C Table I' = 0.  T12's corrected
                           rows (booking V5, cross-check booking V5b) form a null combination; they must not be
                           used with rows dropped.  Used here only as a consistency test.
    T09-2 (+T07-1, T08-1)  origin of the difference between printed Table I rows 3, 4, 7, 8 and V5.
    T15-4, T16-10..12, T17-1..5, T23, T24          C Table II' = T24's corrected Table VI (representation R:
                           paper's rows, per kappa^2) or its canonical localized form (no nabla^2 rows).
    T18-1, T19-2..4, T20-3..4, T21-1..2, T22-1..3, T26-1..3  C Table III' = T26's corrected Table X, entries per
                           kappa kappa~ (canonical form, recommended; R3; R2 = paper's row structure).
    T18-1, T28-5           weight of Table III' in kappa^2 units: nu_III = kappa kappa~/kappa^2 = (D-2)/(8(D-1))
                           -> 1/12 (Erratum item 3 / C v3 Appendix-A sentence are right).
    T29-1, T29-2           mode operator and particular solutions: NOT a T31 input (T31's targets are the
                           right-hand side of (27), whose prefactor -1/a^2 T29 confirms).  Hand-off to T32.
    T29-4, T30-1..6        SK rule (sign reversal, no delta terms in M^2_{+-}), key integrals (Tables IV-VII
                           correct through their printed order; remainders corrected), (55) with nu c and
                           Dop = -(a^2 d_a^2 + 4 a d_a) consistent with (54).  No change of value for T31
                           (T31 recomputes the key integrals exactly with engine_T31.py anyway).
    T24-3, T24-5, T26-2    nabla^2 rows (dropped under (54); exact, see the chapter).

Contents
    NU_PRINTED, NU_CORR    weights (kappa^2 units) of Tables I, II, III, printed reading and corrected.
    TABLE_I_CORR           {'V5': rows, 'V5b': rows}: T12 corrected Table IV (= C Table I'), all 13 rows.
    TABLE_II_CORR          {'R': rows, 'canonical': rows}: T24 corrected Table VI (= C Table II').
    TABLE_III_CORR         {'canonical': rows, 'R3': rows, 'R2': rows}: T26 corrected Table X (= C Table III').
    KERNEL_CLOSED          closed-form canonical kernels (x != x', D = 4) of T24 (1) and T26 (1).
    A row is a tuple (label, struct, nbox, nlap, coef):
        struct in {'33': (aa')^3, '22': (aa')^2 (a^2+a'^2), '2': (aa')^2, '1s': (aa')(a^2+a'^2), '1': (aa')},
        operator = struct * H^(4 - 2 nbox - 2 nlap) * Box^nbox * Lap^nlap  (Box acting on f(x), scale factors
        to the left), coef = {'L': ln x/x, 'W': 1/x, 'W2': 1/x^2, 'l': ln x}, x = y/4.
    Rows with nlap = 0 and struct in {'33', '22'} are the 'rows without nabla^2' that enter Tables VIII-X.

Expected result: no output when imported; running it prints the corrected inputs.
Runtime: < 1 s.
"""
import sympy as sp

R = sp.Rational
D = sp.Symbol('D', positive=True)

SOURCE = {
    'TABLE_I_CORR': 'T12 expected_output/derived.txt, corrected_outputs(): table_IV_corrected_V5 and '
                    'table_IV_corrected_V5b_crosscheck (units kt^2 H^4/(4pi)^4, +bracket coefficients)',
    'TABLE_II_CORR': 'T24 expected_output/derived.txt: "corrected Table VI (representation R)" and '
                     '"canonical localized representation (no nabla^2 rows)" (units kappa^2 H^4/(4pi)^4)',
    'TABLE_III_CORR': 'T26 expected_output/derived.txt: "corrected Table X, R2", "R3", "canonical" '
                      '(units kappa kappa~ H^4/(4pi)^4)',
    'KERNEL_CLOSED': 'T24 corrected output (1); T26 corrected output (1)',
    'NU': 'T04-1/T11-5/T12 (5) (Table I), T18-1/T28-5/T30-5 (Table III)',
}

# weights of the three tables in kappa^2 units (functions of D; D = 4 values in comments)
NU_PRINTED = {'I': ((D - 2)/(8*(D - 1)))**2,      # +1/144 (C v3 Appendix-A sentence, printed header)
              'II': sp.Integer(1),
              'III': (D - 2)/(8*(D - 1))}         # 1/12
NU_CORR = {'I': -4*((D - 2)/(8*(D - 1)))**2,      # -1/36 (T04-1 factor 4, T11-5 sign); moot, Table I' = 0
           'II': sp.Integer(1),
           'III': (D - 2)/(8*(D - 1))}            # 1/12 (kappa kappa~ per prefactor, T18-1)


def _r(label, struct, nbox, nlap, **coef):
    return (label, struct, nbox, nlap, {k: sp.nsimplify(v) for k, v in coef.items() if v != 0})


# ---------------------------------------------------------------------------------------------------
# Table I' (T12): corrected Table IV of Paper A = C Table I.  Null combination (sum of all 13 rows = 0
# pointwise at D = 4).  Its correct nonlocal content is zero.
# ---------------------------------------------------------------------------------------------------
TABLE_I_CORR = {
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
}

# ---------------------------------------------------------------------------------------------------
# Table II' (T24): corrected Table VI of Paper B = C Table II'.  Units kappa^2 H^4/(4pi)^4.
# ---------------------------------------------------------------------------------------------------
TABLE_II_CORR = {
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
        _r("(aa')^2(a^2+a'^2) H^4", '22', 0, 0),
    ],
}

# ---------------------------------------------------------------------------------------------------
# Table III' (T26): corrected Table X of Paper B = C Table III'.  Units kappa kappa~ H^4/(4pi)^4.
# The 1/x^2 entries (W2) of the (aa')^3 H^4 and (aa')^2(a^2+a'^2) H^4 rows must be kept together:
# they combine to a multiple of (aa')^2 (a-a')^2 H^4 / x^2.
# ---------------------------------------------------------------------------------------------------
TABLE_III_CORR = {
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
}

# ---------------------------------------------------------------------------------------------------
# closed-form canonical kernels at x != x', D = 4:
#   -iM~^2 = (coupling) H^8/(4pi)^4 [ p^3 Phi_pp + p^2 s Phi_ps + p s^2 Phi_ss ],  p = aa', s = a^2 + a'^2
# ---------------------------------------------------------------------------------------------------
y = sp.Symbol('y')
KERNEL_CLOSED = {
    'II': {'pp': 3840/y**4 - 384/y**3, 'ps': -1920/y**4, 'ss': sp.Integer(0)},      # per kappa^2 (T24 (1))
    'III': {'pp': -1536*(y + 4)/y**4, 'ps': sp.Integer(0), 'ss': sp.Integer(0)},   # per kappa kappa~ (T26 (1))
    'I': {'pp': sp.Integer(0), 'ps': sp.Integer(0), 'ss': sp.Integer(0)},          # T08-1, T12 (4)
}

# ---------------------------------------------------------------------------------------------------
# finite local H^4 a^2 coefficients d3 of the regulated (pre-counterterm) self-mass in the bookkeeping that
# pairs with each table representation; B/C sign: -iM~^2 contains + i kappa^2 d3 (H^4 a^2/16 pi^2) delta^4,
# kappa^2 units, D = 4 (no pole in any sector).  Used only by check_pairing.py (consistency of the pairing).
# ---------------------------------------------------------------------------------------------------
LOCAL_D3 = {
    ('II', 'R'): R(265, 6),        # T23 (5), bookkeeping (L); T23 expected_output/check_laurent.txt
    ('III', 'R2'): R(-917, 72),    # T25 (3); T25 expected_output/check_laurent.txt
    ('III', 'R3'): R(-5, 3),       # T25 (4) (R3 = canonical as distributions, T26 (2))
    ('I', 'V5'): R(-47, 20),       # T11 (4): A-convention d3 = 47/20 -> B/C sign -47/20; T11 derived.txt d_D4
    ('I', 'V5b'): R(337, 180),     # T11 derived.txt d_D4, booking V5b: A-convention -337/180 -> B/C +337/180
}
LOCAL_4PT_D3 = R(2)                # T03 (2): 2 i kappa^2 (H^4 a^2/16 pi^2) delta^4 (finite, separate from T11's d3)

TABLES_CORR = {'I': TABLE_I_CORR, 'II': TABLE_II_CORR, 'III': TABLE_III_CORR}
RESULT_OF = {'I': 'VIII', 'II': 'IX', 'III': 'X'}


def no_nabla_rows(rows):
    """the rows that enter Tables VIII-X: struct (aa')^3 or (aa')^2(a^2+a'^2), no Lap"""
    return [r for r in rows if r[3] == 0 and r[1] in ('33', '22')]


if __name__ == '__main__':
    print("weights (kappa^2 units) at D = 4: printed", {k: v.subs(D, 4) for k, v in NU_PRINTED.items()},
          " corrected", {k: v.subs(D, 4) for k, v in NU_CORR.items()})
    for t, reps in TABLES_CORR.items():
        for rep, rows in reps.items():
            print(f"Table {t}' representation {rep} ({len(rows)} rows; {len(no_nabla_rows(rows))} without nabla^2):")
            for (lab, st, nb, nl, c) in rows:
                print(f"   {lab:34s} {c}")
    print("closed-form kernels:", KERNEL_CLOSED)
