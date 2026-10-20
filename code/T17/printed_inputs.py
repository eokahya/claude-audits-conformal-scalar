"""printed_inputs.py -- every printed input used by T17, as sympy objects with their source.

Paper B = S. Boran, E. O. Kahya, S. Park, arXiv:1704.05880v3.  Tables read from page images
(pp. 32-36, rendered at 200 and 400 dpi).  The printed Totals are NOT here (they are targets; see
printed_targets.py, which is used only for comparison).

Notation used in the row expressions
    X(y)        the propagator function of the row: A for an f(A) row, B for f(B), C for f(C)
    F(y)        the CC scalar function of (32)
    Derivative  d/dy (primes in the paper);  [g]' = Derivative(g, y)
    Iop(g, n)   the iterated integral I^n[g] of KW07 (I.68) = Paper B (84)
    CA, CAi     C_A and C_A^{-1} of (63)
A table row 'f_{X(A)}' etc. is transcribed literally.  The header of every table is
    f_X = C_A f_X(A) + f_X(B) + C_C f_X(C)          (Table XI: no f(B) row)
(Table XII prints 'f_beta2(A)' twice in its header; the second is read as f_beta2(B), the label of
the row actually printed.)  (62) has -C_C in front of its C term; the sign s_C = +1 / -1 is a switch.

Reading notes (all switchable in TABLE_VARIANTS):
    XIX_C   the printed f_eps3(C) row contains A, A' (not C, C').  'literal' keeps A, 'corrected'
            replaces them by C, C'.
    XVIII_A, XIX_A  the brackets printed as 'I^|AF'] ' and 'I^|A'F']' (a broken '[') are read as
            I[AF'] and I[A'F'] (the only reading that parses).
"""
import sympy as sp
from engine import Xf, Ff, Iop, y, D

X = Xf(y)
F = Ff(y)
Aonly = sp.Function("Aonly")(y)        # used only for the literal Table XIX C row (A inside a C row)
CA, CAi = sp.symbols("C_A C_Ai")


def d(g, n=1):
    return sp.Derivative(g, (y, n))


def I(g, n=1):
    return Iop(g, n)


Xp, Fp, Fpp = d(X), d(F), d(F, 2)
h = D / 2 - 1          # (D/2 - 1)
R = sp.Rational

# ---------------------------------------------------------------------------
# (63), p. 8:  C_A = (D-1)/(D-3),  C_C = 2 (D-2)/(D-3)
# ---------------------------------------------------------------------------
C_A_printed = (D - 1) / (D - 3)
C_C_printed = 2 * (D - 2) / (D - 3)

# ---------------------------------------------------------------------------
# (32) p. 5, (46) p. 6, (47)-(48) p. 7 : transcribed in engine.py (F_fn, A_fn, B_fn, C_fn)
# ---------------------------------------------------------------------------
SOURCES = {
    "F": "(32), p.5: F = H^{D-2}/(4pi)^{D/2} Gamma(D/2-1) (4/y)^{D/2-1}",
    "A": "(46), p.6",
    "B": "(47), p.7 (leading 'i Delta_cf' read as F(y))",
    "C": "(48), p.7 (leading 'i Delta_cf' read as F(y))",
    "CA_CC": "(63), p.8",
}


def rows_alpha(XX, factor=2):
    # Table XI, p.32 (printed factor 2; ledger T16-8: factor 1)
    return factor * I(XX * d(F, 2), 2)


def rows_beta2(XX):
    # Table XII, p.32, f(A) and f(C) rows
    XXp = d(XX)
    return (-h * D / 4 * (XX * F) + h * R(1, 2) * (D - 1) * I(XXp * F) + I(XXp * Fp)
            - R(1, 2) * (D - 1) * I(XXp * Fp, 2))


def rows_gamma1(XX):
    # Table XIII, p.33
    XXp = d(XX)
    q = D**2 - 4 * D + 4
    return (-h * (D / 2) * q * (XX * F) + h * (D - 1) * q * I(XXp * F)
            + ((h**2 - 1) * (2 - y) - 2 * (D - 1)) * I(XXp * Fp)
            + h * (D - 1) * I(XXp * Fp, 2) + (D - 1) * y * I(XXp * Fp)
            - (D - 1) * R(1, 4) * q * I(XXp * Fp, 2))


def rows_gamma2(XX):
    # Table XIV, p.33
    XXp = d(XX)
    return (-h * (D / 4) * y * d(XX * F) + h * (D - 1) * R(1, 2) * y * (XXp * F)
            - R(1, 2) * y * ((4 * y - y**2) * d(XXp * Fp) + D * (2 - y) * (XXp * Fp))
            + (2 - y) * R(1, 2) * y * (XXp * Fp) - (D - 1) * y * I(XXp * Fp))


def rows_gamma3(XX):
    # Table XV, p.34
    XXp = d(XX)
    return (-h * (D / 4) * ((D - 1) * y * d(XX * F) + y**2 * d(XX * F, 2))
            + h * (D - 1) * R(1, 2) * ((D - 1) * y * (XXp * F) + y**2 * d(XXp * F))
            - 2 * y * (XXp * Fp)
            + (2 - y) * R(1, 2) * ((D - 1) * y * (XXp * Fp) + y**2 * d(XXp * Fp))
            - (D - 1) * R(1, 2) * ((D - 1) * y * I(XXp * Fp) + y**2 * (XXp * Fp)))


def rows_delta(XX, with_CAi):
    # Table XVI, p.34; the C_A^{-1} term is printed in the A row only
    XXp = d(XX)
    r = h * R(1, 4) * I(XX * Fp, 2) - I(XX * Fpp, 2) + R(1, 4) * I(XXp * Fp, 3)
    if with_CAi:
        r += CAi * I(XX * Fpp, 2)
    return r


def rows_eps1(XX, with_CAi):
    # Table XVII, p.35
    XXp = d(XX)
    r = (-h * (D / 4) * (R(1, 2) * I(XX * F) - XX * F)
         + h * R(1, 8) * (D**2 - 4 * D + 4) * I(XX * Fp, 2)
         + h * (D - 1) * (R(1, 2) * I(XXp * F, 2) - I(XXp * F))
         + (h**2 - 1 - h) * R(1, 2) * I(XXp * Fp, 3) - R(1, 2) * I(y * XXp * Fp, 2)
         + 2 * I(XXp * Fp, 2) + (-2 * I(XXp * Fp) + I(y * d(XXp * Fp), 2))
         - (D - 1) * (R(1, 2) * I(XXp * Fp, 3) - I(XXp * Fp, 2)))
    if with_CAi:
        r += -CAi * 2 * (D - 1) * I(XXp * Fp) - CAi * (h * (D - 1) * I(XX * Fp) + (D - 1) * I(XXp * Fp, 2))
    return r


def rows_eps2(XX, with_CAi):
    # Table XVIII, p.35
    XXp = d(XX)
    r = h * R(1, 4) * y * I(XX * Fp) + R(1, 4) * I(XX * Fp, 2)
    if with_CAi:
        r += -CAi * (D / 2) * (h * I(XX * Fp) + I(XXp * Fp, 2))
    return r


def rows_eps3(XX, with_CAi, glyph_n=1):
    # Table XIX, p.36.  glyph_n: the broken 'I^[A'F']' of the A row read as I^1 (default) or I^2 (T16-9);
    # the C row prints a clean I[C'F'] (here: A'F') at that place, so glyph_n applies to the A row only.
    XXp = d(XX)
    gn = glyph_n if with_CAi else 1
    r = (h * R(1, 2) * (R(1, 2) * (D - 1) * y * I(XX * Fp) + R(1, 2) * y**2 * (XX * Fp))
         + R(1, 2) * (R(1, 2) * (D - 1) * y * I(XXp * Fp, gn) + R(1, 2) * y**2 * I(XXp * Fp)))
    if with_CAi:
        r += -CAi * (h * y * (XX * Fp) + y * I(XXp * Fp))
    return r


def rows_zeta(XX, with_CAi):
    # Table XX, p.36
    XXp = d(XX)
    r = (h * R(1, 2) * (R(1, 2) * I(XX * Fp, 3) - I(XX * Fp, 2)) + I(XX * Fpp, 2)
         - R(1, 2) * I(XXp * Fp, 3) + h * R(1, 2) * I(XX * Fp, 2))
    if with_CAi:
        r += -CAi * I(XX * Fpp, 2) + CAi * (-2 * I(XX * Fpp, 2) + R(1, 2) * I(XXp * Fp, 3))
    return r


# ---------------------------------------------------------------------------
# B rows (X = B)
# ---------------------------------------------------------------------------
def B_rows(gamma1_B=R(1, 4), eps2_yBFprime=False):
    """gamma1_B: the printed factor 1/4 of f_gamma1(B) (T16-12: derivation gives 1/2);
    eps2_yBFprime: replace the last term -(1/2) y[BF] of f_eps2(B) by -(1/2) y[BF'] (T16-9)."""
    XX = X
    XXp = d(XX)
    return {
        "beta2": -(D - 1) * I(XXp * Fp),                                         # Table XII
        "gamma1": -(D - 1) * gamma1_B * (D**2 - 4 * D + 4) * I(XXp * Fp),         # Table XIII
        "gamma2": -(D - 1) * y * (XXp * Fp),                                      # Table XIV
        "gamma3": -(D - 1) * ((D - 1) * y * (XXp * Fp) + y**2 * d(XXp * Fp)),     # Table XV
        "delta": -R(1, 2) * I(XX * Fpp, 2) - I(XX * Fpp, 2),                      # Table XVI
        "eps1": (-h**2 * I(XX * Fpp, 2) - 2 * (D - 1) * (R(1, 2) * I(XXp * Fp, 2) - I(XXp * Fp))
                 + h * I(XX * Fp) + (D / 2) * I(XXp * Fp, 2) - h**2 * (XX * F)
                 + 2 * (D - 1) * I(XXp * Fp)),                                    # Table XVII
        "eps2": (-R(1, 2) * y * I(XX * Fpp) - (I(XX * Fp) + I(y * XX * Fpp))
                 + (D / 2) * I(XXp * Fp, 2)
                 - R(1, 2) * ((4 * y - y**2) * (XX * Fpp) + D * (2 - y) * (XX * Fp))
                 - R(1, 2) * y * (XX * (Fp if eps2_yBFprime else F))),            # Table XVIII
        "eps3": (-R(1, 2) * ((D - 1) * y * I(XX * Fpp) + y**2 * (XX * Fpp))
                 - h * (I(XX * Fp) + I(y * XX * Fpp)) - y * (XX * Fp) - y**2 * (XX * Fpp)
                 + y * I(XXp * Fp)
                 - R(1, 2) * ((D - 1) * y * (XX * Fp) + y**2 * (XX * Fpp))),      # Table XIX
        "zeta": (I(XX * Fpp, 2) - h * R(1, 2) * I(XX * Fp, 2)
                 + (2 * I(XX * Fpp, 2) - R(1, 2) * I(XXp * Fp, 3)) + I(XX * Fpp, 2)),  # Table XX
    }


OPERATORS = ["alpha", "beta2", "gamma1", "gamma2", "gamma3", "delta", "eps1", "eps2", "eps3", "zeta"]
TABLE_OF = dict(zip(OPERATORS, ["XI", "XII", "XIII", "XIV", "XV", "XVI", "XVII", "XVIII", "XIX", "XX"]))


def rows(variant=None):
    """Return {op: {'A': expr, 'B': expr or 0, 'C': expr, 'C_uses_A': bool}} for the printed rows.
    In every row expression the symbol X stands for the propagator of that row; for the literal
    Table XIX C row the A function is used inside the C row (flag C_uses_A)."""
    v = dict(TABLE_VARIANTS)
    v.update(variant or {})
    Br = B_rows()
    out = {}
    simple = {"alpha": rows_alpha, "beta2": rows_beta2, "gamma1": rows_gamma1,
              "gamma2": rows_gamma2, "gamma3": rows_gamma3}
    for op in OPERATORS:
        if op in simple:
            fa = fc = simple[op](X)
        else:
            fn = {"delta": rows_delta, "eps1": rows_eps1, "eps2": rows_eps2,
                  "eps3": rows_eps3, "zeta": rows_zeta}[op]
            fa, fc = fn(X, True), fn(X, False)
        out[op] = {"A": fa, "B": Br.get(op, sp.Integer(0)), "C": fc,
                   "C_uses_A": (op == "eps3" and v["XIX_C"] == "literal")}
    return out


TABLE_VARIANTS = {"XIX_C": "literal"}


def printed_groups(alpha_factor=2, XIX_C="literal", XIX_glyph=1, gamma1_B=R(1, 4), eps2_yBFprime=False):
    """Printed rows split into the groups of the header implied by (62) (ledger T16-7):
        f_X = C_A*A_CA + A_unit + B + s_C*C_C*C
    A_CA = C_A part of f_X(A) (term 2), A_unit = coefficient of C_A^{-1} in f_X(A) (terms 1, 3, 4),
    B = f_X(B) (terms 5-8), C = f_X(C) (term 9).  Switches implement the readings/typo corrections of
    ledger T16-8 (alpha factor), T16-9 (XIX C row, XIX glyph, XVIII y[BF']) and T16-12 (gamma1(B) factor)."""
    Br = B_rows(gamma1_B, eps2_yBFprime)
    out = {}
    simple = {"beta2": rows_beta2, "gamma1": rows_gamma1, "gamma2": rows_gamma2, "gamma3": rows_gamma3}
    for op in OPERATORS:
        if op == "alpha":
            base_A = base_C = rows_alpha(X, alpha_factor)
            unit = sp.Integer(0)
        elif op in simple:
            base_A = base_C = simple[op](X)
            unit = sp.Integer(0)
        else:
            fn = {"delta": rows_delta, "eps1": rows_eps1, "eps2": rows_eps2, "eps3": rows_eps3,
                  "zeta": rows_zeta}[op]
            if op == "eps3":
                fa, fc = fn(X, True, XIX_glyph), fn(X, False)
            else:
                fa, fc = fn(X, True), fn(X, False)
            fa = sp.expand(fa)
            unit = fa.coeff(CAi, 1)
            base_A = fa.coeff(CAi, 0)
            base_C = fc
        out[op] = {"A_CA": base_A, "A_unit": unit, "B": Br.get(op, sp.Integer(0)), "C": base_C,
                   "C_uses_A": (op == "eps3" and XIX_C == "literal")}
    return out

DEFAULT_INPUTS = {
    "C_A": C_A_printed,
    "C_C": C_C_printed,
    "s_C": +1,                 # +1: header sign (+C_C);  -1: sign of (62) (-C_C)
    "variant": {"XIX_C": "literal"},
}

if __name__ == "__main__":
    r = rows()
    for op in OPERATORS:
        print("Table", TABLE_OF[op], op)
        for k in "ABC":
            print("  f(%s) =" % k, r[op][k])
        print("  C row uses A:", r[op]["C_uses_A"])
