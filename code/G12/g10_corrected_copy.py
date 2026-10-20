# PROVENANCE: unchanged copy of code/G10/corrected_G10.py (G10 route-L engine / G10 transcription of the ledger tables),
# copied into code/G12 so that G12 is standalone. Used only in check_G12b part (B5).
"""corrected_G10.py -- G10: OUR corrected inputs (ledger baseline) for C Tables I-III, rows without nabla^2.

Purpose
    The ledger baseline of G10.  Transcribed by G10 directly from the owner tasks' expected outputs
    (not from T31's copy):
      Table I'  = T12 corrected Table IV, bookings V5 and V5b  (code/T12/expected_output/derived.txt,
                  'corrected_outputs()'; a null combination: its correct nonlocal kernel is 0, T08-1).
      Table II' = T24 corrected Table VI, representation R and canonical localized form
                  (code/T24/expected_output/derived.txt, '(3)' and '(4) canonical content').
      Table III'= T26 corrected Table X, R2, R3 and canonical (code/T26/expected_output/derived.txt,
                  'SEQUENTIAL PASS').
    Only the rows without nabla^2 are listed: under C (54) the nabla^2 rows give exactly 0 (Lap acts on a
    function of x that no longer depends on x after the phase is dropped; ledger T30-6).
    Weights in kappa^2 units (ledger): nu_I = -1/36 (T04-1, T11-5; moot), nu_II = 1, nu_III = 1/12 (T18-1).

Row format
    (label, p, N, coef) with p = 3: (aa')^3, p = 22: (aa')^2(a^2+a'^2); operator H^4 (Box/H^2)^N;
    coef = {'L': ln x/x, 'W': 1/x, 'W2': 1/x^2}.  W2 entries occur only in H^4 rows with
    c33 = -2 c22, i.e. as c22 (aa')^2 (a-a')^2 H^4/x^2 (checked in check_G10b).
Expected result: no output when imported.  Runtime < 1 s.
"""
import sympy as sp

R = sp.Rational
NU = {'I': R(-1, 36), 'II': 1, 'III': R(1, 12)}

TABLE_I = {
    'V5': [("(aa')^3 Box^3/H^2", 3, 3, {'L': R(9, 5)}),
           ("(aa')^3 Box^2", 3, 2, {'L': 9, 'W': R(-21, 5)}),
           ("(aa')^3 H^2 Box", 3, 1, {'L': R(-243, 5), 'W': R(243, 5)}),
           ("(aa')^3 H^4", 3, 0, {'L': R(234, 5), 'W': R(-537, 5)}),
           ("(aa')^2(a^2+a'^2) Box^3/H^2", 22, 3, {'L': R(-9, 10)}),
           ("(aa')^2(a^2+a'^2) Box^2", 22, 2, {'L': R(-99, 10), 'W': R(-9, 10)}),
           ("(aa')^2(a^2+a'^2) H^2 Box", 22, 1, {'L': R(162, 5), 'W': R(-237, 10)}),
           ("(aa')^2(a^2+a'^2) H^4", 22, 0, {'L': -18, 'W': 33})],
    'V5b': [("(aa')^3 Box^3/H^2", 3, 3, {'L': R(-11, 5)}),
            ("(aa')^3 Box^2", 3, 2, {'L': 1, 'W': R(-41, 5)}),
            ("(aa')^3 H^2 Box", 3, 1, {'L': R(397, 5), 'W': R(163, 5)}),
            ("(aa')^3 H^4", 3, 0, {'L': R(-726, 5), 'W': R(-57, 5)}),
            ("(aa')^2(a^2+a'^2) Box^3/H^2", 22, 3, {'L': R(11, 10)}),
            ("(aa')^2(a^2+a'^2) Box^2", 22, 2, {'L': R(61, 10), 'W': R(11, 10)}),
            ("(aa')^2(a^2+a'^2) H^2 Box", 22, 1, {'L': R(-278, 5), 'W': R(-37, 10)}),
            ("(aa')^2(a^2+a'^2) H^4", 22, 0, {'L': 78, 'W': -15})],
}

TABLE_II = {
    'R': [("(aa')^3 Box^3/H^2", 3, 3, {'L': R(1, 3)}),
          ("(aa')^3 Box^2", 3, 2, {'L': R(-28, 3), 'W': R(-35, 3)}),
          ("(aa')^3 H^2 Box", 3, 1, {'L': R(209, 6), 'W': R(-8, 3)}),
          ("(aa')^3 H^4", 3, 0, {'L': -35, 'W': R(107, 2)}),
          ("(aa')^2(a^2+a'^2) Box^3/H^2", 22, 3, {'L': R(-1, 6)}),
          ("(aa')^2(a^2+a'^2) Box^2", 22, 2, {'L': R(17, 12), 'W': R(-1, 6)}),
          ("(aa')^2(a^2+a'^2) H^2 Box", 22, 1, {'L': R(-11, 3), 'W': R(-23, 12)}),
          ("(aa')^2(a^2+a'^2) H^4", 22, 0, {'L': 3, 'W': R(9, 2)})],
    'canonical': [("(aa')^3 Box^3/H^2", 3, 3, {'L': R(-5, 4)}),
                  ("(aa')^3 Box^2", 3, 2, {'L': 8, 'W': R(-5, 4)}),
                  ("(aa')^3 H^2 Box", 3, 1, {'L': -17, 'W': R(11, 2)}),
                  ("(aa')^3 H^4", 3, 0, {'L': 12, 'W': -6}),
                  ("(aa')^2(a^2+a'^2) Box^3/H^2", 22, 3, {'L': R(5, 8)}),
                  ("(aa')^2(a^2+a'^2) Box^2", 22, 2, {'L': R(-5, 2), 'W': R(5, 8)}),
                  ("(aa')^2(a^2+a'^2) H^2 Box", 22, 1, {'L': R(5, 2), 'W': R(-5, 4)})],
}

TABLE_III = {
    'canonical': [("(aa')^3 Box^3/H^2", 3, 3, {'L': 2}),
                  ("(aa')^3 Box^2", 3, 2, {'L': 4, 'W': 2}),
                  ("(aa')^3 H^2 Box", 3, 1, {'L': -40, 'W': 8}),
                  ("(aa')^3 H^4", 3, 0, {'L': 48, 'W': -24})],
    'R3': [("(aa')^3 Box^3/H^2", 3, 3, {'L': 2}),
           ("(aa')^3 Box^2", 3, 2, {'L': 4, 'W': 2}),
           ("(aa')^3 H^2 Box", 3, 1, {'L': -16, 'W': 8}),
           ("(aa')^3 H^4", 3, 0, {'W2': 24}),
           ("(aa')^2(a^2+a'^2) H^2 Box", 22, 1, {'L': -12}),
           ("(aa')^2(a^2+a'^2) H^4", 22, 0, {'L': 24, 'W': -12, 'W2': -12})],
    'R2': [("(aa')^3 Box^4/H^4", 3, 4, {'L': R(-5, 36)}),
           ("(aa')^3 Box^3/H^2", 3, 3, {'L': R(9, 2), 'W': R(-5, 36)}),
           ("(aa')^3 Box^2", 3, 2, {'L': R(-113, 6), 'W': R(38, 9)}),
           ("(aa')^3 H^2 Box", 3, 1, {'L': R(178, 9), 'W': R(1541, 18)}),
           ("(aa')^3 H^4", 3, 0, {'L': 2, 'W': -193, 'W2': -18}),
           ("(aa')^2(a^2+a'^2) Box^4/H^4", 22, 4, {'L': R(5, 72)}),
           ("(aa')^2(a^2+a'^2) Box^3/H^2", 22, 3, {'L': R(-5, 24), 'W': R(5, 72)}),
           ("(aa')^2(a^2+a'^2) Box^2", 22, 2, {'L': 6, 'W': R(-5, 72)}),
           ("(aa')^2(a^2+a'^2) H^2 Box", 22, 1, {'L': R(-265, 18), 'W': R(211, 36)}),
           ("(aa')^2(a^2+a'^2) H^4", 22, 0, {'L': 6, 'W': -3, 'W2': 9})],
}

# local H^4 a^2 delta^4 coefficients d3 of the regulated self-mass paired with each bookkeeping
# (ledger: T31 corrected output (4), T32 (4)); units i kappa^2 H^4 a^2 delta^4/(4 pi)^2, nu included.
LOCAL_D3 = {('II', 'R'): R(265, 6), ('II', 'canonical'): R(-5, 2),
            ('III', 'R2'): R(-917, 72), ('III', 'R3'): R(-5, 3), ('III', 'canonical'): R(-5, 3),
            ('I', 'V5'): R(-47, 20), ('I', 'V5b'): R(337, 180)}
FOURPOINT = 2          # conformal 4-point H^4 a^2 delta^4 term (T03), same units
