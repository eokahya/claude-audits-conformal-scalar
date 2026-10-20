"""printed_inputs.py -- every printed input of Paper A used by task T08, with its source.

Source: S. Boran, E. O. Kahya, S. Park, arXiv:1409.7753v2 (Paper A), read from page renders
(300 dpi) of the PDF; page numbers refer to that PDF.

Contents
  * COEFF_67        : the seven coefficients of (66) as printed in (67)            [p. 9]
  * COEFF_60        : the seven coefficients obtained by expanding printed (60)   [p. 8]
                      (derived in the notes, Sec. 'Coefficients'; recomputed in derived.py
                      from the transcription EQ60_TERMS below)
  * EQ60_TERMS      : transcription of the bracket of (60) as (coefficient, operator, X)
  * Table V  (p.20), Table VI (p.21), Table VII (p.21), Table VIII (p.21): transcribed as
    functions of a Ctx (engine.py), one entry per external operator.  Every term is
    written exactly as printed; known reading ambiguities / suspected misprints are
    switchable through the 'variant' dictionary (default = as printed):
       'VI_gamma1_last' : 'printed' -> I[y I[F'X''] + y I^2[F X^(3)]]  (unprimed F, as printed)
                          'primed'  -> I[y I[F'X''] + y I^2[F'X^(3)]]
       'VI_gamma2_32y'  : 'printed' -> -32 y (I[F'X''] + I^2[F X^(3)])  (unprimed F, as printed)
                          'primed'  -> -32 y (I[F'X''] + I^2[F'X^(3)])
       'VI_eps1_first'  : 'DD2'     -> (1/2)(D-2) 2D  = D(D-2)     (literal reading)
                          'D2sq'    -> (1/2)(D-2)^2 D              (alternative reading)
       'VI_beta_swap'   : False     -> beta1: (1/2)(D-2)^2 I^4, beta2: -(D-2)(D-1) I^4 (as printed)
                          True      -> the two rows exchanged
       'V_third_label'  : 'zeta'    -> third row of Table V acts with zeta (= nabla^4, as (78) says)
                          'delta'   -> with delta (literal label of Table V)
       'VII_eps1_sign'  : 'printed' -> Table VII eps1: +4(D-1)(I^3[F'X''] + I^4[F'X^(3)])  (as printed)
                          'flipped' -> -4(D-1)(I^3[F'X''] + I^4[F'X^(3)])  (makes the identity hold;
                                       found by check_identity_tables.py)
                          'gamma_equiv' -> eps1 row as printed, the same correction moved into the
                                       gamma1 and gamma2 rows (equivalent decomposition)
Ledger map (sequential pass): the switches that the corrections ledger fixes are
    V_third_label='zeta' (T05-2), VI_beta_swap=True (T06-1), VI_gamma1_last='primed' and
    VI_gamma2_32y='primed' (T06-2, confirmed as a typo in T08 seq_check.py section B),
    VII_eps1_sign='flipped' (T07-1); the coefficients are those of (60) (T04-2), not COEFF_67.
    derived.VARIANT_CORRECTED is exactly this set.
Runtime: negligible.
"""
import sympy as sp
from engine import Dq, K, D, Ctx

# --------------------------------------------------------------------------
# (67) as printed, p. 9
# --------------------------------------------------------------------------
Ds = D
COEFF_67 = {
    "1a": -4 * (Ds - 1) / (Ds - 3),
    "2a": -2 * (Ds - 2) / (Ds - 3),
    "3a": 4 * (Ds - 2) / (Ds - 3),
    "b": sp.Integer(4),
    "1c": 2 * (Ds - 2) ** 2 / ((Ds - 3) * (Ds - 2)),
    "2c": 2 / ((Ds - 3) * (Ds - 2)),
    "3c": (Ds - 1) / ((Ds - 3) * (Ds - 2)),
}

# --------------------------------------------------------------------------
# (60) as printed, p. 8.  Bracket {...} after -kappa~^2 i Delta_cf, written as a list of
# (coefficient, operator-polynomial, propagator).  Operator polynomials are in the
# commuting symbols d0 (=partial_0), d0p (=partial'_0), L (=nabla^2), with
# partial^2 = -d0^2 + L, partial'^2 = -d0p^2 + L  (61).
# --------------------------------------------------------------------------
d0, d0p, L = sp.symbols("d0 d0p L")
box_x = -d0 ** 2 + L
box_xp = -d0p ** 2 + L
EQ60_TERMS = [
    (-4 * (Ds - 1) / (Ds - 3), box_x * box_xp, "A"),
    (8 / ((Ds - 3) * (Ds - 2)), box_x * box_xp, "C"),
    (-4 / (Ds - 3), -L * box_xp - L * box_x, "A"),
    (-4 / (Ds - 3), ((Ds - 3) * d0 ** 2 + L) * box_xp / (Ds - 2) + ((Ds - 3) * d0p ** 2 + L) * box_x / (Ds - 2), "C"),
    (2 * (Ds - 4) / (Ds - 3), L ** 2, "A"),
    (sp.Integer(4), L * d0 * d0p, "B"),
    (2 / ((Ds - 3) * (Ds - 2)), (Ds - 3) ** 2 * d0 ** 2 * d0p ** 2 + (Ds - 3) * L * (d0p ** 2 + d0 ** 2) + L ** 2, "C"),
]

OPS = ["alpha", "beta1", "beta2", "gamma1", "gamma2", "gamma3", "delta", "eps1", "eps2", "eps3", "zeta"]

DEFAULT_VARIANT = {
    "VI_gamma1_last": "printed",
    "VI_gamma2_32y": "printed",
    "VI_eps1_first": "DD2",
    "VI_beta_swap": False,
    "V_third_label": "zeta",
    "VII_eps1_sign": "printed",
}


def _h(c):
    """shorthands for a Ctx"""
    P = c.P
    I = lambda n, f: f.I(n)
    y = lambda k, f: f.ymul(k)
    return P, I, y


def table_V(c, variant=DEFAULT_VARIANT):
    """Table V (p. 20): F(y) nabla^4 X(y)."""
    P, I, y = _h(c)
    r = {
        "gamma1": (I(1, P(1, 2)) - I(2, P(1, 3))) * (4 * (Dq ** 2 - 1)),
        "eps1": I(3, P(1, 3)) * (4 * (Dq + 1)),
    }
    third = "zeta" if variant["V_third_label"] == "zeta" else "delta"
    r[third] = I(4, P(0, 4))
    return r


def table_VI(c, variant=DEFAULT_VARIANT):
    """Table VI (p. 21): F(y) d0^2 d0'^2 X(y)."""
    P, I, y = _h(c)
    I4 = I(4, P(0, 4))
    r = {}
    r["alpha"] = I4
    b1 = I4 * (K(1) / 2 * (Dq - 2) ** 2)
    b2 = I4 * (-(Dq - 2) * (Dq - 1))
    if variant["VI_beta_swap"]:
        b1, b2 = b2, b1
    r["beta1"], r["beta2"] = b1, b2
    last_inner = P(1, 3) if variant["VI_gamma1_last"] == "primed" else P(0, 3)
    g1 = (I4 * (K(1) / 2 * (Dq - 2) ** 3 * (Dq - 1))
          - (I(2, P(1, 1)) + I(3, P(1, 2)) + I(4, P(1, 3))) * (2 * (Dq - 1))
          + (I(1, P(1, 2)) + I(2, P(1, 3))) * 12 + y(1, I(1, P(1, 2)) + I(2, P(1, 3))) * 40
          - y(2, I(1, P(1, 2)) + I(2, P(1, 3))) * 26
          + (I(2, P(1, 2)) + I(3, P(1, 3))) * (8 * (Dq - 1))
          + (y(1, I(1, P(1, 3))) * (-48) + y(2, I(1, P(1, 3))) * 64 - y(3, I(1, P(1, 3))) * 20)
          + (I(2, P(1, 3)) * (-24) + I(1, y(1, I(1, P(1, 3)))) * 28 - I(1, y(2, I(1, P(1, 3)))) * 14) * (Dq - 1)
          - I(1, y(1, I(1, P(1, 2))) + y(1, I(2, last_inner))) * (20 * (Dq - 1)))
    r["gamma1"] = g1
    inner32 = P(1, 3) if variant["VI_gamma2_32y"] == "primed" else P(0, 3)
    g2 = (y(1, I(3, P(0, 4))) * (K(1) / 2 * (Dq - 2) ** 2)
          - y(1, I(1, P(1, 2)) + I(2, inner32)) * 32
          - (I(2, P(1, 2)) + I(3, P(1, 3))) * (12 * (Dq - 1))
          + (I(2, P(1, 3)) * 24 - I(1, y(1, I(1, P(1, 3)))) * 12) * (Dq - 1)
          + y(1, I(1, P(1, 3))) * 48 - y(2, I(1, P(1, 3))) * 26)
    r["gamma2"] = g2
    r["gamma3"] = ((y(2, I(2, P(0, 4))) + y(1, I(3, P(0, 4)))) * (K(1) / 2 * (Dq - 2) ** 2)
                   + y(1, I(3, P(0, 4))) * (K(1) / 2 * (Dq - 2) ** 3))
    r["delta"] = -I4
    first = (Dq - 2) * Dq if variant["VI_eps1_first"] == "DD2" else K(1) / 2 * (Dq - 2) ** 2 * Dq
    e1 = (I4 * first
          + I(1, y(1, I(2, P(0, 4)))) * (2 * (Dq - 2))
          - I(1, y(2, I(2, P(0, 4)))) * (K(1) / 2 * (Dq - 2))
          - I(1, y(1, I(3, P(0, 4)))) * (K(1) / 2 * (Dq - 2) * Dq)
          - I(5, P(0, 4)) * (K(1) / 4 * (Dq - 2) ** 3)
          - I4 * ((Dq - 2) ** 2)
          - I4 * ((Dq - 2) * (Dq - 1))
          + (I(3, P(1, 1)) + I(4, P(1, 2)) + I(5, P(1, 3)))
          + I(2, y(1, I(1, P(1, 2))) + y(1, I(2, P(1, 3)))) * 10
          - (I(3, P(1, 2)) + I(4, P(1, 3))) * 4
          + I(2, y(2, I(1, P(1, 3)))) * 7
          - I(2, y(1, I(1, P(1, 3)))) * 14
          + I(3, P(1, 3)) * 12)
    r["eps1"] = e1
    r["eps2"] = ((I(3, P(1, 2)) + I(4, P(1, 3))) * 6 + I(2, y(1, I(1, P(1, 3)))) * 6 - I(3, P(1, 3)) * 12)
    r["eps3"] = y(1, I(3, P(0, 4))) * (-(Dq - 2))
    r["zeta"] = I4 + I(5, P(0, 4)) * (K(1) / 2 * (Dq - 2))
    return r


def table_VII(c, variant=DEFAULT_VARIANT):
    """Table VII (p. 21): F(y) nabla^2 (d0^2 + d0'^2) X(y)."""
    P, I, y = _h(c)
    S2 = I(1, P(1, 2)) + I(2, P(1, 3))
    r = {}
    r["gamma1"] = ((I(2, P(1, 2)) + I(3, P(1, 3))) * (8 * (Dq - 1) ** 2)
                   - S2 * (8 * (Dq - 1))
                   + y(1, S2) * (16 * (Dq - 1))
                   + y(1, I(1, P(1, 3))) * (-16 * (Dq - 1)) + y(2, I(1, P(1, 3))) * (8 * (Dq - 1))
                   - I(2, P(1, 3)) * (8 * (Dq - 1) * (Dq + 4))
                   + I(1, y(1, I(1, P(1, 3)))) * (4 * (Dq - 1) ** 2))
    r["gamma2"] = ((I(1, P(1, 1)) + I(2, P(1, 2)) + I(3, P(1, 3))) * (4 * (Dq - 1))
                   - (I(2, P(1, 2)) + I(3, P(1, 3))) * (12 * (Dq - 1))
                   + y(1, S2) * (8 * (Dq - 1))
                   + y(2, I(1, P(1, 3))) * (2 * (Dq - 1))
                   + I(2, P(1, 3)) * (24 * (Dq - 1))
                   - I(1, y(1, I(1, P(1, 3)))) * (12 * (Dq - 1)))
    r["delta"] = -I(4, P(0, 4))
    r["eps1"] = (I(4, P(0, 4)) * (-(Dq - 2) * (Dq - 1))
                 + (I(3, P(1, 2)) + I(4, P(1, 3))) * ((-4 if variant.get("VII_eps1_sign", "printed") == "flipped" else 4) * (Dq - 1))
                 + I(3, P(1, 3)) * (4 * (Dq + 4))
                 - I(2, y(1, I(1, P(1, 3)))) * (2 * (Dq - 1)))
    r["eps2"] = ((I(3, P(1, 2)) + I(4, P(1, 3))) * 6 + I(2, y(1, I(1, P(1, 3)))) * 6 - I(3, P(1, 3)) * 12)
    r["eps3"] = y(1, I(3, P(0, 4))) * (-(Dq - 2))
    r["zeta"] = I(4, P(0, 4)) * 2 + I(5, P(0, 4)) * (K(1) / 2 * (Dq - 2))
    if variant.get("VII_eps1_sign", "printed") == "gamma_equiv":
        # keep the printed eps1 row; add the same correction -8(D-1) eps1[S], S = I^3[F'X''] + I^4[F'X^(3)],
        # rewritten with eps1[g] = gamma1[4(y-2)g'' + 2(D-1)g'] + gamma2[4g'']  (exact on functions of y)
        S1 = I(2, P(1, 2)) + I(3, P(1, 3))      # S'
        S2 = I(1, P(1, 2)) + I(2, P(1, 3))      # S''
        c = -8 * (Dq - 1)
        r["gamma1"] = r["gamma1"] + (y(1, S2) * 4 - S2 * 8 + S1 * (2 * (Dq - 1))) * c
        r["gamma2"] = r["gamma2"] + S2 * (4 * c)
    return r


def table_VIII(c, variant=DEFAULT_VARIANT):
    """Table VIII (p. 21): F(y) nabla^2 d0 d0' B(y)  (title misprinted as nabla^2(d0 d0'^2)B)."""
    P, I, y = _h(c)
    S2 = I(1, P(1, 2)) + I(2, P(1, 3))
    r = {}
    r["gamma1"] = ((I(1, P(1, 1)) + I(2, P(1, 2)) + I(3, P(1, 3))) * (2 * (Dq - 1))
                   - (I(2, P(1, 2)) + I(3, P(1, 3))) * (4 * (Dq ** 2 - 1))
                   + (S2 * 4 - y(1, S2) * 2) * (Dq - 1)
                   + (y(1, I(1, P(1, 3))) * 8 - y(2, I(1, P(1, 3))) * 2) * (Dq - 1)
                   + I(2, P(1, 3)) * (4 * (Dq - 1) * (Dq + 4))
                   - I(1, y(1, I(1, P(1, 3)))) * (2 * (Dq - 1) * (Dq + 4)))
    r["gamma2"] = I(2, P(1, 3)) * (-12 * (Dq - 1))
    r["delta"] = I(4, P(0, 4)) * (K(1) / 2)
    r["eps1"] = (I(4, P(0, 4)) * (K(1) / 2 * (Dq - 2) * (Dq - 1))
                 + (I(3, P(1, 2)) + I(4, P(1, 3))) * (2 * (Dq + 1))
                 + I(2, y(1, I(1, P(1, 3)))) * (Dq + 4)
                 - I(3, P(1, 3)) * (2 * (Dq + 4)))
    r["eps2"] = y(1, I(3, P(0, 4))) * (K(1) / 2) + I(3, P(1, 3)) * 6
    r["eps3"] = y(2, I(2, P(0, 4))) * (K(1) / 2) + y(1, I(3, P(0, 4))) * (K(1) / 2 * (Dq - 1))
    r["zeta"] = -I(4, P(0, 4)) - I(5, P(0, 4)) * (K(1) / 4 * (Dq - 2))
    return r


# component label -> (identity table, propagator)
COMPONENTS = {
    "1a": (table_VI, "A"), "2a": (table_V, "A"), "3a": (table_VII, "A"), "b": (table_VIII, "B"),
    "1c": (table_VI, "C"), "2c": (table_V, "C"), "3c": (table_VII, "C"),
}
