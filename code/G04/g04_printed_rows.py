"""g04_printed_rows.py -- printed rows and headers of Tables XXI-XXXI of Paper B (G04 copy).

PROVENANCE: verbatim copy of code/T22/printed_inputs.py (the T22 transcription, which T22's
check_transcriptions.py found identical to the two independent transcriptions of T20 and T21), with the
import of T22's engine replaced by the four symbols of g04sym.py.  G04 re-read the following entries from a
fresh 200 dpi render of pp. 37-44 and found them as encoded here: the headers of all eleven tables, f_beta1(4A),
f_eps1(2A), f_gamma1(2A), f_gamma3(B) (see check_G04a.py output, section 0).

--- original docstring of code/T22/printed_inputs.py ---
printed_inputs.py -- every printed input used by T22, as sympy objects with their source.

Paper B = S. Boran, E. O. Kahya, S. Park, arXiv:1704.05880v3.  Tables XXI-XXXI read from the page
images of pp. 37-44 (rendered at 200 and 300 dpi).  The printed Totals are NOT here (they are
targets; see printed_targets.py, used only for comparison).

Notation used in the row expressions
    X(y)        the propagator function of the row: A for an (nA) row, B for (B), C for (nC)
    Af(y)       the A function where it appears literally inside a C row (Table XXVIII f(4C))
    F(y)        the CC scalar function of (32)
    Derivative  d/dy (primes, and the superscripts (2), (3), of the paper); [g]' = Derivative(g, y)
    Iop(g, n)   the iterated indefinite integral I^n[g] of (84)
    Q(X)        shorthand for I^3[F X^(3)] - I^2[F X^(2)] (it occurs in almost every table)
Every C row of Tables XXI-XXXI is printed as the corresponding A row with A -> C (checked line by
line on the page images), except the single term flagged in Table XXVIII f(4C).  The C rows are
therefore generated here as row_A(X) with X = C, plus that exception.

Headers: HEADERS[op] is the list of (coefficient, row label) of the printed header line
    f_op = sum coefficient * f_op(label),
with C1..C4 of (105).

Reading notes and switchable variants (VARIANT_DEFAULTS):
    XXIV_B      'printed': f_gamma1(B) contains +2(D^2-1)(y I[F'B'']); 'flipped': that sign reversed
                (the single change that reproduces both printed divergent coefficients, check_pairs.py).
    XXVIII_4C   'literal' keeps the printed  -I[y I[F'A''] - y F'C']  in f_eps1(4C);
                'corrected' replaces A'' by C''.
    XXVIII_B    the second line of f_eps1(B) begins without an operator sign before its first term
                (1/2)(D-1)(D+2) I^2[F'B']; read as '+' ('plus', default) or '-' ('minus').
    XXVIII_hdr  'printed': +C1 f(1A) - C2 f(2A) + C2 f(3A) + ... ;
                'regular': the pattern of the other tables, -C1 f(2A) - C2 f(3A).
    XXX_4A      'printed': header without a 4A term; 'added': + C4 f_eps3(4A) appended.
    XXXI_4A     'literal': f_zeta(4A) and f_zeta(4C) contain -2(I^3[F X^(2)] - I^2[F X^(2)]);
                'corrected': -2(I^3[F X^(3)] - I^2[F X^(2)]).
    XXXI_hdr    the header prints '+C4 f_delta(4A)'.  'zeta4A' (default) reads it as the table's own
                f_zeta(4A) row (label typo); 'delta4A' uses Table XXVII's f_delta(4A) = 2 Q(A).
"""
import sympy as sp
from g04sym import Xf, Ff, Af, Iop, y, D

X = Xf(y)
F = Ff(y)
AA = Af(y)
R = sp.Rational


def d(g, n=1):
    return sp.Derivative(g, (y, n))


def I(g, n=1):
    return Iop(g, n)


Fp, Fpp = d(F), d(F, 2)


def Q(XX):
    """I^3[F X^(3)] - I^2[F X^(2)]"""
    return I(F * d(XX, 3), 3) - I(F * d(XX, 2), 2)


# ---------------------------------------------------------------------------
# (105), p. 13
# ---------------------------------------------------------------------------
C1, C2, C3, C4 = sp.symbols("C1 C2 C3 C4")
C_PRINTED = {C1: sp.Integer(4), C2: 4 * (D - 2) / (D - 3), C3: 4 / (D - 3), C4: 4 * (D - 1) / (D - 3)}

SOURCES = {
    "F": "(32), p.5: F = H^{D-2}/(4pi)^{D/2} Gamma(D/2-1) (4/y)^{D/2-1}",
    "A": "(46), p.6",
    "B": "(47), p.7 (leading 'i Delta_cf' read as F(y), i.e. the (aa')^{D/2-1} factor stripped)",
    "C": "(48), p.7 (idem)",
    "C1..C4": "(105), p.13",
    "rows/headers": "Tables XXI-XXXI, pp.37-44",
}


# ---------------------------------------------------------------------------
# Table XXI (alpha), p.37
# ---------------------------------------------------------------------------
def alpha_rows(XX, v):
    return {"4A": 2 * Q(XX)}


# Table XXII (beta1), p.37
def beta1_rows(XX, v):
    return {"4A": 2 * (D - 2) * (D - 1) * Q(XX) + 8 * I(Fp * d(XX))}


# Table XXIII (beta2), p.37
def beta2_rows(XX, v):
    return {"3A": -2 * (D - 1) * I(Fp * d(XX)),
            "4A": -(D - 2) ** 2 * Q(XX) - 2 * I(Fp * d(XX)) - R(1, 2) * (D - 2) ** 2 * (F * XX)}


# Table XXIV (gamma1), p.38
def gamma1_rows(XX, v):
    X1, X2, X3 = d(XX), d(XX, 2), d(XX, 3)
    r2 = (-16 * (D - 1) * (y * I(Fp * X2)) - 48 * (D - 1) * I(Fp * X2, 2) + 16 * (D - 1) * I(y * Fp * X2))
    r3 = (-(D - 4) * (D - 1) ** 2 * I(Fp * X1) + 2 * (D - 1) * (2 * D - 17) * I(Fp * X2, 2)
          + (D - 2) * (D - 1) ** 2 * I(Fpp * X1, 2)
          - 2 * (D - 1) * (D + 5) * (y * I(Fp * X2)) + 8 * D * (D - 1) * I(Fp * X2))
    W = F * X2 - Fpp * XX            # [F X'' - F'' X]
    r4 = (
        # line 1
        -D / 2 * (D - 2) * ((4 * y - y**2) * F * X2 + D * (2 - y) * F * X1)
        + D / 4 * (D - 2) ** 2 * (D - 1) * (F * XX) - D / 4 * (D - 2) ** 2 * (D - 1) * I(Fp * XX)
        # line 2
        + R(1, 2) * (D - 2) * (D - 1) * ((4 * y - y**2) * F * X2 + D * (2 - y) * F * X1)
        - R(1, 2) * (D - 2) ** 2 * (y * (F * X1) + y * I(W))
        # line 3
        - R(1, 4) * (D - 2) ** 3 * (D - 1) * ((F * XX) + I(W, 2)) + (D - 2) * (D - 1) ** 2 * I(Fp * X1)
        # line 4
        + R(1, 2) * (D - 2) * (D - 1) * I((4 * y - y**2) * Fp * X2 + D * (2 - y) * Fp * X1)
        - R(1, 2) * (D - 2) ** 2 * (y * d(F * XX) - y * I(W))
        # line 5
        - R(1, 4) * (D - 2) ** 3 * (D - 1) * ((F * XX) - I(W, 2)) + (D - 2) ** 2 * (2 - y) * I(Fp * X1)
        - (D - 2) ** 2 * (D - 1) * I(Fp * X1, 2)
        # line 6
        + 6 * (D - 2) * (D - 1) * I(Fp * X2, 2) + (D - 2) * (D - 1) ** 2 * I(Fpp * X1, 2)
        # line 7
        - (D - 2) ** 3 * (D - 1) * Q(XX) + 2 * (D - 2) ** 2 * (y * I(F * X3, 2) - y * I(F * X2))
        - 2 * (D - 1) * (I(Fp * X2, 3) - I(Fp * X1, 2))
        # line 8
        + 8 * (y * I(Fp * X2) - y * (Fp * X1)) - 2 * (D - 1) * (1 - y) * (I(Fp * X2, 2) - I(Fp * X1))
        + (4 * y**3 - 16 * y**2) * d(Fp * X1) + D * (4 * y - 8) * (y * (Fp * X1))
        # line 9
        + 2 * (D - 2) * (D - 1) * (y * I(Fp * X1)) - 2 * (D - 2) * (D - 1) * I(Fp * X1, 2)
        - 6 * (D - 2) * (D - 1) * I(Fp * X1) + 2 * (D - 1) * (D + 3) * I(Fp * X2, 3)
        # line 10
        - 24 * (y**2 + 1) * I(Fp * X2) - 8 * (D - 1) * I(y * I(Fp * X2)) + 8 * (y**2 * (Fp * X2))
        - 2 * (D - 1) ** 2 * (y * I(Fp * X2, 2)) - (14 * D - 86) * (y * I(Fp * X2))
        # line 11
        + (D - 1) * (12 * D - 80) * I(Fp * X2, 2) + 24 * (D - 1) * (y * I(Fp * X2))
        - 24 * (D - 1) * I(Fp * X2) - 24 * (D - 1) * I(Fp * X2, 2)
    )
    return {"2A": r2, "3A": r3, "4A": r4}


def gamma1_B(v=None):
    sB = -1 if (v or {}).get("XXIV_B") == "flipped" else 1
    B = X
    B1, B2 = d(B), d(B, 2)
    return (-60 * (D - 1) * I(Fp * B2, 2) - 4 * (D - 1) * (y * I(Fp * B2)) + 4 * (D - 1) * I(y * Fp * B2)
            - (D - 1) * (D * (D - 1) - 4) * I(Fp * B1) + 2 * (D - 1) * (2 * D - 23) * I(Fp * B2, 2)
            + (D - 2) * (D - 1) ** 2 * I(Fpp * B1, 2)
            + sB * 2 * (D**2 - 1) * (y * I(Fp * B2)) + 8 * D * (D - 1) * I(Fp * B2) + 2 * (D - 2) * (D - 1) * I(Fp * B1))


# Table XXV (gamma2), p.39
def gamma2_rows(XX, v):
    X1, X2 = d(XX), d(XX, 2)
    r2 = -8 * (D - 1) * y * I(Fp * X2) + 8 * (D - 1) * I(Fp * X2, 2) + 8 * (D - 1) * I(y * Fp * X2)
    r3 = -6 * (D - 1) * y * I(Fp * X2) + 8 * (D - 1) * I(Fp * X2, 2) + R(1, 2) * (D**2 - 2) * (D - 1) * I(Fp * X1)
    r4 = (D / 2 * (D - 2) * (D - 1) * I(Fp * X1) - (D - 2) ** 2 * y * d(F * XX)
          + 4 * (y * I(Fp * X2) - y * (Fp * X1)) - 14 * (y * I(Fp * X2)) + 16 * (D - 1) * I(Fp * X2, 2)
          + 4 * (y**2 * (Fp * X2)) + 4 * (D - 1) * (y * I(Fp * X2)))
    return {"2A": r2, "3A": r3, "4A": r4}


# Table XXVI (gamma3), p.40
def gamma3_rows(XX, v):
    X1, X2, X3 = d(XX), d(XX, 2), d(XX, 3)
    W = F * X2 - Fpp * XX
    r3 = (-(D - 4) * (D - 1) * (y * I(Fp * X1)) + (D - 2) * (D - 1) * (I(Fp * X1) + I(y * Fpp * X1))
          - 2 * (D - 1) * (y * I(Fp * X2) + y**2 * I(Fp * X2)) + 4 * (D - 1) * I(y * Fp * X2))
    r4 = (-R(1, 4) * (D - 2) ** 2 * (y**2 * d(F * XX, 2) + y**2 * W)
          - R(1, 4) * (D - 3) ** 2 * (y * d(F * XX) + y * I(W)) + (D - 2) * (D - 1) * (y * (Fp * X1))
          + R(1, 4) * (D - 2) ** 2 * (D - 1) * (y * I(W) - y * d(F * XX)) + (D - 2) * (D - 1) * I(d(y * Fp) * X1)
          - D * (D - 2) ** 2 * (y * I(F * X3, 2) - y * I(F * X2)) - (D - 2) ** 2 * (y**2 * I(F * X3) - y**2 * (F * X2))
          - 2 * (y * I(Fp * X2) - y * (Fp * X1)) - 2 * (D - 1) * (y * (Fp * X1)) + 4 * (D - 1) * I(y * Fp * X2)
          - 12 * (y * (Fp * X2)) + 2 * (y**2 * (Fp * X2)))
    return {"3A": r3, "4A": r4}


def gamma3_B():
    return 4 * (D - 1) * (y * (Fp * d(X, 2)))


# Table XXVII (delta), p.41
def delta_rows(XX, v):
    return {"2A": Q(XX), "3A": Q(XX), "4A": 2 * Q(XX)}


def delta_B():
    return 2 * Q(X)


# Table XXVIII (eps1), p.42
def eps1_rows(XX, v, which="A"):
    X1, X2, X3 = d(XX), d(XX, 2), d(XX, 3)
    r1 = 4 * (D - 1) * I(Fp * X1) - 4 * (D + 1) * I(Fp * X2, 2)
    r2 = (4 * (y * I(Fp * X1)) + 2 * (D - 1) * I(Fp * X1, 2) - 4 * I(Fp * X1) - 8 * I(y * Fp * X2, 2)
          - 4 * (D - 5) * I(Fp * X2, 3) + 4 * I(Fp * X2, 2) + (D - 2) * (D - 1) * Q(XX))
    r3 = ((D / 2 - 1) * (D - 1) * I(F * X2, 2) + R(1, 2) * (D - 4) * (D - 1) * I(Fp * X1, 2)
          + R(1, 2) * (D * (D - 7) + 26) * I(Fp * X2, 3) - R(1, 2) * (D - 2) * (D - 1) * I(Fpp * X1, 3)
          + 4 * (D - 1) * I(Fp * X1) + (D - 1) * I(y * Fp * X2, 2) - 4 * (D - 1) * I(Fp * X2, 2)
          + (D - 2) * (D - 1) * Q(XX))
    # the A'' inside -I[y I[F'A''] - y F'X'] (line 6); literal C row keeps A
    if which == "C" and v["XXVIII_4C"] == "literal":
        Xin2 = d(AA, 2)
    else:
        Xin2 = X2
    r4 = (
        -D / 8 * (D - 2) ** 2 * I(F * X1, 2) - R(1, 4) * (D - 2) * I((4 * y - y**2) * (F * X2) + D * (2 - y) * (F * X1))
        + R(1, 4) * (D - 2) ** 3 * I(F * XX) + (D - 2) ** 2 * (F * XX)
        + R(1, 2) * (D - 2) * (D - 1) * (I(F * X2, 2) - I(Fp * X1, 2))
        - R(1, 4) * (D - 2) * I((4 * y - y**2) * Fp * X2 + D * (2 - y) * Fp * X1, 2)
        - R(1, 2) * (D - 1) ** 2 * I(Fp * X1, 3) + R(1, 2) * (D - 2) * (D - 5) * I(Fp * X2, 3)
        - R(1, 2) * (D - 2) * (D - 1) * I(Fpp * X1, 3)
        + 4 * (D - 1) * I(y * F * X2 - y * I(F * X2)) - (D - 2) * I(y**2 * F * X2 - y**2 * I(F * X2))
        - 2 * D * (D - 2) * Q(XX)
        + D * (D - 2) * I(y * I(F * X3, 2) - y * I(F * X2)) + 2 * (D - 2) * (2 * D - 3) * Q(XX)
        + R(1, 2) * (D - 3) ** 3 * (I(F * X3, 4) - I(F * X2, 3)) - I(y * I(Fp * Xin2) - y * Fp * X1)
        + (I(Fp * X2, 3) - I(Fp * X1, 2)) - (D - 2) * I(y * Fp * X1, 2)
        + 3 * (D - 2) * I(Fp * X1, 2) + 4 * I(Fp * X1) - 2 * I(Fp * X2, 4) + 7 * I(Fp * X2, 3)
        + 2 * I(y**2 * Fp * X2, 2) + (D - 1) * I(y * I(Fp * X2), 2)
        - 12 * (D - 3) * I(Fp * X2, 3) + I(y * Fp * X2, 2) - 12 * I(y * Fp * X2, 2) + 12 * I(Fp * X2, 2)
    )
    r7 = 4 * I(Fp * X1) - 4 * (D + 1) * I(Fp * X2, 2)
    return {"1A": r1, "2A": r2, "3A": r3, "4A": r4, "7A": r7}


def eps1_B(v):
    B = X
    B1, B2, B3 = d(B), d(B, 2), d(B, 3)
    line1 = (R(1, 2) * (D - 2) * (D - 1) * I(F * B2, 2) + 3 * I(Fp * B1, 2) - 4 * (D - 7) * I(Fp * B2, 3)
             - 2 * I(y * Fp * B2, 2) + 4 * I(Fp * B2, 2))
    s = 1 if v["XXVIII_B"] == "plus" else -1
    # the missing operator sign at the start of line 2 belongs to its first term only
    line2 = (s * R(1, 2) * (D - 1) * (D + 2) * I(Fp * B1, 2) + R(1, 4) * (2 * (D - 2) * (D - 5) + 64) * I(Fp * B2, 3)
             - R(1, 2) * (D - 2) * (D - 1) * I(Fpp * B1, 3))
    rest = ((D - 1) * I(y * Fp * B2, 2) - 4 * (D - 1) * I(Fp * B2, 2) + (D - 2) * I(Fp * B1, 2)
            + 4 * (y * I(F * B3, 2) - y * I(F * B2)) + 2 * (D - 2) * (D - 1) * Q(B))
    return line1 + line2 + rest


# Table XXIX (eps2), p.43
def eps2_rows(XX, v):
    X1, X2 = d(XX), d(XX, 2)
    r2 = 2 * (y * I(Fp * X1)) - 2 * I(Fp * X1, 2) - 6 * I(Fp * X2, 3) - 4 * I(y * Fp * X2, 2)
    r3 = D / 2 * (D / 2 - 1) * I(F * X2, 2) - 6 * I(Fp * X2, 3)
    r4 = (D / 4 * (D - 2) * I(F * X2, 2) - 2 * (I(Fp * X2, 3) - I(Fp * X1, 2)) + 2 * I(y * Fp * X2 + y * Fpp * X1, 2)
          - 4 * I(Fp * X1) - 10 * I(Fp * X2, 2) - 2 * I(y * Fp * X2, 2))
    return {"2A": r2, "3A": r3, "4A": r4}


def eps2_B():
    return 4 * (y * I(F * d(X, 3), 2) - y * I(F * d(X, 2)))


# Table XXX (eps3), p.43
def eps3_rows(XX, v):
    X2, X3 = d(XX, 2), d(XX, 3)
    P_ = y * I(F * X3, 2) - y * I(F * X2)
    r2 = (D - 2) * P_
    r3 = (D / 2 - 1) * (y * I(F * X2)) + ((D / 2 - 1) - 2) * I(y * Fp * X2, 2) + (D - 2) * P_
    r4 = (R(1, 2) * (D - 2) * (y * I(F * X2)) + R(1, 2) * (D - 2) * I(y * Fp * X2, 2) + 2 * (D - 2) * P_
          - 2 * I(y * Fp * X2, 2))
    return {"2A": r2, "3A": r3, "4A": r4}


def eps3_B():
    B2, B3 = d(X, 2), d(X, 3)
    return 2 * (y**2 * I(F * B3) - y**2 * (F * B2)) + 2 * (D - 2) * (y * I(F * B3, 2) - y * I(F * B2))


# Table XXXI (zeta), p.44
def zeta_rows(XX, v):
    X1, X2, X3 = d(XX), d(XX, 2), d(XX, 3)
    T4 = I(F * X3, 4) - I(F * X2, 3)
    r1 = -2 * Q(XX)
    r2 = -I(Fp * X1, 3) + 2 * I(Fp * X2, 4) - R(1, 2) * (D - 2) * T4 - 2 * Q(XX)
    r3 = -R(1, 4) * (D - 2) * (I(Fp * X2, 4) + I(F * X2, 3)) + I(Fp * X2, 4) - R(1, 2) * (D - 2) * T4 - 2 * Q(XX)
    if v["XXXI_4A"] == "literal":
        mid = I(F * X2, 3) - I(F * X2, 2)
    else:
        mid = Q(XX)
    r4 = -(D - 2) * T4 - 2 * mid + 3 * I(Fp * X2, 4) - R(1, 4) * (D - 2) * (I(Fp * X2, 4) + I(F * X2, 3))
    r7 = -2 * Q(XX)
    return {"1A": r1, "2A": r2, "3A": r3, "4A": r4, "7A": r7}


def zeta_B():
    B = X
    B1, B2, B3 = d(B), d(B, 2), d(B, 3)
    return (-R(1, 4) * (D - 2) * I(F * B2, 3) - R(1, 2) * I(Fp * B1, 3) + 2 * I(Fp * B2, 4)
            - R(1, 4) * (D - 2) * I(Fp * B2, 4) - R(1, 2) * I(Fp * B1, 3) + I(Fp * B2, 4)
            - (D - 2) * (I(F * B3, 4) - I(F * B2, 3)) - 4 * Q(B))


OPERATORS = ["alpha", "beta1", "beta2", "gamma1", "gamma2", "gamma3", "delta", "eps1", "eps2", "eps3", "zeta"]
TABLE_OF = dict(zip(OPERATORS, ["XXI", "XXII", "XXIII", "XXIV", "XXV", "XXVI", "XXVII", "XXVIII", "XXIX",
                                "XXX", "XXXI"]))

VARIANT_DEFAULTS = {"XXIV_B": "printed", "XXVIII_4C": "literal", "XXVIII_B": "plus", "XXVIII_hdr": "printed",
                    "XXX_4A": "printed", "XXXI_4A": "literal", "XXXI_hdr": "zeta4A"}

_A_FUN = {"alpha": alpha_rows, "beta1": beta1_rows, "beta2": beta2_rows, "gamma1": gamma1_rows,
          "gamma2": gamma2_rows, "gamma3": gamma3_rows, "delta": delta_rows, "eps1": eps1_rows,
          "eps2": eps2_rows, "eps3": eps3_rows, "zeta": zeta_rows}


def headers(variant=None):
    v = dict(VARIANT_DEFAULTS)
    v.update(variant or {})
    H = {
        "alpha": [(C4, "4A"), (-C4, "4C")],
        "beta1": [(C4, "4A"), (-C4, "4C")],
        "beta2": [(-C2, "3A"), (C4, "4A"), (C3, "3C"), (-C4, "4C")],
        "gamma1": [(-C1, "2A"), (-C2, "3A"), (C4, "4A"), (C1, "B"), (C3, "3C"), (-C4, "4C")],
        "gamma2": [(-C1, "2A"), (-C2, "3A"), (C4, "4A"), (C3, "3C"), (-C4, "4C")],
        "gamma3": [(-C2, "3A"), (C4, "4A"), (C1, "B"), (C3, "3C"), (-C4, "4C")],
        "delta": [(-C1, "2A"), (-C2, "3A"), (C4, "4A"), (C1, "B"), (C3, "3C"), (-C4, "4C")],
        "eps1": [(C1, "1A"), (-C2, "2A"), (C2, "3A"), (C4, "4A"), (-C1, "7A"), (C1, "B"), (C3, "3C"), (-C4, "4C")],
        "eps2": [(-C1, "2A"), (-C2, "3A"), (C4, "4A"), (C1, "B"), (C3, "3C"), (-C4, "4C")],
        "eps3": [(-C1, "2A"), (-C2, "3A"), (C1, "B"), (C3, "3C"), (-C4, "4C")],
        "zeta": [(C1, "1A"), (-C1, "2A"), (-C2, "3A"), (C4, "4A"), (-C1, "7A"), (C1, "B"), (C3, "3C"), (-C4, "4C")],
    }
    if v["XXVIII_hdr"] == "regular":
        H["eps1"] = [(C1, "1A"), (-C1, "2A"), (-C2, "3A"), (C4, "4A"), (-C1, "7A"), (C1, "B"), (C3, "3C"), (-C4, "4C")]
    if v["XXX_4A"] == "added":
        H["eps3"] = H["eps3"] + [(C4, "4A")]
    if v["XXXI_hdr"] == "delta4A":
        H["zeta"] = [(c, ("delta4A" if lab == "4A" else lab)) for c, lab in H["zeta"]]
    return H


def rows(variant=None):
    """Return {op: {label: expr}}.  In an expression the symbol X(y) stands for the propagator of that
    row (A for nA, B for B, C for nC); Af(y) is always A."""
    v = dict(VARIANT_DEFAULTS)
    v.update(variant or {})
    out = {}
    for op in OPERATORS:
        fa = _A_FUN[op](X, v) if op != "eps1" else eps1_rows(X, v, "A")
        fc = _A_FUN[op](X, v) if op != "eps1" else eps1_rows(X, v, "C")
        r = dict(fa)
        if "3A" in fc:
            r["3C"] = fc["3A"]
        if "4A" in fc:
            r["4C"] = fc["4A"]
        Bfun = {"gamma1": gamma1_B, "gamma3": gamma3_B, "delta": delta_B, "eps2": eps2_B,
                "eps3": eps3_B, "zeta": zeta_B}.get(op)
        if op == "eps1":
            r["B"] = eps1_B(v)
        elif op == "gamma1":
            r["B"] = gamma1_B(v)
        elif Bfun:
            r["B"] = Bfun()
        if op == "zeta":
            r["delta4A"] = 2 * Q(X)
        out[op] = r
    return out


def prop_of(label):
    """propagator used for X in a row with this label"""
    if label == "B":
        return "B"
    if label.endswith("C"):
        return "C"
    return "A"


DEFAULT_INPUTS = {"C": dict(C_PRINTED), "variant": dict(VARIANT_DEFAULTS)}

if __name__ == "__main__":
    r = rows()
    H = headers()
    for op in OPERATORS:
        print("Table", TABLE_OF[op], op, "header:", " ".join("%s*f(%s)" % (c, l) for c, l in H[op]))
        for k, e in r[op].items():
            print("   f(%s) has %d terms" % (k, len(sp.Add.make_args(sp.expand(e)))))
