"""printed_tables.py -- printed inputs of Paper A (arXiv:1409.7753v2) used by G01, with sources.

Read from page renders (200 dpi) of the arXiv v2 PDF; page numbers are PDF pages.

  COEFF_67(D)        the seven coefficients of (66) as printed in (67)                         [p. 9]
  EQ60(D)            the bracket of (60), transcribed as (coefficient, operator polynomial, X)  [p. 8]
                     in commuting symbols d0, d0p (= d'_0), L (= nabla^2), with
                     d^2 = -d0^2 + L, d'^2 = -d0p^2 + L  [(61)];  coeff_from_60(D) expands it.
  Tables V-VIII      identity tables [pp. 20-21], row functions of (ctx, X, variant)
  Tables IX-XIX      coefficient-function tables [pp. 22-27]: header slots (which C multiplies which
                     row) and rows.  Reading of pp. 22-27 against pp. 20-21 (done by eye, term by term):
                       IX   (1a),(1c)          = Table VI alpha row
                       X    (1a),(1c)          = -(D-2)(D-1) I^4[F X^(4)]   (= Table VI *beta2* row)
                       XI   (1a),(1c)          = 1/2 (D-2)^2 I^4[F X^(4)]   (= Table VI *beta1* row)
                       XII  (1a),(1c) = VI gamma1 (incl. the unprimed 'y I^2[F X^(3)]');
                            (2a),(2c) = V gamma1; (3a),(3c) = VII gamma1; (b) = VIII gamma1
                       XIII (1a) = VI gamma2 (incl. unprimed 'I^2[F A^(3)]' and the stray ']');
                            (1c) = VI gamma2 with C, EXCEPT its first term reads 1/2(D-2)^2 y I^3[F B^(4)];
                            (3a),(3c) = VII gamma2; (b) = VIII gamma2;   no (2a),(2c) slots
                       XIV  (1a),(1c) = VI gamma3
                       XV   (1a) = VI delta, (3a) = VII delta, (b) = VIII delta, (1c), (3c) likewise;
                            header: 'C1a f_delta(1c)' (printed C1a in the (1c) slot); no (2a),(2c)
                       XVI  (1a),(1c) = VI eps1 ('1/2(D-2)2D' read as D(D-2)); (2a),(2c) = V eps1;
                            (3a),(3c) = VII eps1 as printed (+4(D-1)(I^3[F'X'']+I^4[F'X^(3)])); (b) = VIII eps1
                       XVII (1a),(3a),(1c),(3c) = VI/VII eps2 (identical rows), (b) = VIII eps2
                       XVIII(1a),(3a),(1c),(3c) = VI/VII eps3, (b) = VIII eps3
                       XIX  (1a),(1c) = VI zeta; (2a),(2c) = I^4[F X^(4)] (Table V third row);
                            (3a),(3c) = VII zeta; (b) = VIII zeta
                     So the printed rows are encoded by reusing the row functions of Tables V-VIII,
                     with the explicit deviations listed above as switches.
Variant switches (default = literal print):
  VI_gamma1_last  'printed' | 'primed'      VI_gamma2_32y 'printed' | 'primed'
  VI_beta         'printed' (beta1: 1/2(D-2)^2, beta2: -(D-2)(D-1)) | 'swapped'
  V_third         'delta' (literal label) | 'zeta'
  VII_eps1_sign   'printed' (+4(D-1)) | 'flipped' (-4(D-1))
  XIII_1c_first   'B' (printed) | 'C'
  XV_1c_slot      '1a' (printed C1a) | '1c'
  X_XI_rows       'printed' | 'as_VI_printed' (diagnostic: rows copied from the literal Table VI)
"""
import sympy as sp

R = sp.Rational

LITERAL = dict(VI_gamma1_last="printed", VI_gamma2_32y="printed", VI_beta="printed", V_third="delta",
               VII_eps1_sign="printed", XIII_1c_first="B", XV_1c_slot="1a", X_XI_rows="printed")


def COEFF_67(D):
    D = sp.Integer(D)
    return {"1a": -4 * (D - 1) / (D - 3), "2a": -2 * (D - 2) / (D - 3), "3a": 4 * (D - 2) / (D - 3),
            "b": sp.Integer(4), "1c": 2 * (D - 2) ** 2 / ((D - 3) * (D - 2)),
            "2c": 2 / ((D - 3) * (D - 2)), "3c": (D - 1) / ((D - 3) * (D - 2))}


d0, d0p, L = sp.symbols("d0 d0p L")


def EQ60(D):
    D = sp.Integer(D)
    bx, bxp = -d0 ** 2 + L, -d0p ** 2 + L
    return [
        (-4 * (D - 1) / (D - 3), bx * bxp, "A"),
        (8 / ((D - 3) * (D - 2)), bx * bxp, "C"),
        (-4 / (D - 3), -L * bxp, "A"),
        (-4 / (D - 3), -L * bx, "A"),
        (-4 / (D - 3) / (D - 2), ((D - 3) * d0 ** 2 + L) * bxp, "C"),
        (-4 / (D - 3) / (D - 2), ((D - 3) * d0p ** 2 + L) * bx, "C"),
        (2 * (D - 4) / (D - 3), L ** 2, "A"),
        (sp.Integer(4), L * d0 * d0p, "B"),
        (2 / ((D - 3) * (D - 2)), (D - 3) ** 2 * d0 ** 2 * d0p ** 2 + (D - 3) * L * (d0p ** 2 + d0 ** 2) + L ** 2, "C"),
    ]


def coeff_from_60(D):
    """Expand the bracket of (60) and read off the seven coefficients of the structures of (66)."""
    tot = {X: sp.expand(sum(c * op for c, op, XX in EQ60(D) if XX == X)) for X in "ABC"}
    out = {}
    for X, tag in (("A", "a"), ("C", "c")):
        P = sp.Poly(tot[X], d0, d0p, L)
        mons = {m: P.coeff_monomial(d0 ** m[0] * d0p ** m[1] * L ** m[2]) for m in P.monoms()}
        assert set(mons) <= {(2, 2, 0), (0, 0, 2), (2, 0, 1), (0, 2, 1)}, mons
        assert mons.get((2, 0, 1), 0) == mons.get((0, 2, 1), 0)
        out["1" + tag] = mons.get((2, 2, 0), 0)
        out["2" + tag] = mons.get((0, 0, 2), 0)
        out["3" + tag] = mons.get((2, 0, 1), 0)
    PB = sp.Poly(tot["B"], d0, d0p, L)
    assert PB.monoms() == [(1, 1, 1)]
    out["b"] = PB.coeff_monomial(d0 * d0p * L)
    return {k: sp.Rational(v) for k, v in out.items()}


# ----------------------------------------------------------------------------------------------
# identity tables V-VIII (pp. 20-21): row functions  row(c, X, D, var) -> PowFn
# notation:  P(a, b) = F^(a) X^(b),  I(n, f) = I^n[f],  Y(k, f) = y^k f
# ----------------------------------------------------------------------------------------------
def _h(c, X):
    P = lambda a, b: c.P(a, b, X)
    return P, c.I, c.Y


def table_V(c, X, D, var):
    P, I, Y = _h(c, X)
    D = sp.Integer(D)
    r = {"gamma1": (I(1, P(1, 2)) - I(2, P(1, 3))) * (4 * (D ** 2 - 1)),
         "eps1": I(3, P(1, 3)) * (4 * (D + 1))}
    r["zeta" if var["V_third"] == "zeta" else "delta"] = I(4, P(0, 4))
    return r


def table_VI(c, X, D, var):
    P, I, Y = _h(c, X)
    D = sp.Integer(D)
    I4 = I(4, P(0, 4))
    J2 = I(1, P(1, 2)) + I(2, P(1, 3))
    r = {"alpha": I4}
    b1, b2 = I4 * (R(1, 2) * (D - 2) ** 2), I4 * (-(D - 2) * (D - 1))
    if var["VI_beta"] == "swapped":
        b1, b2 = b2, b1
    r["beta1"], r["beta2"] = b1, b2
    last = P(1, 3) if var["VI_gamma1_last"] == "primed" else P(0, 3)
    r["gamma1"] = (I4 * (R(1, 2) * (D - 2) ** 3 * (D - 1))
                   - (I(2, P(1, 1)) + I(3, P(1, 2)) + I(4, P(1, 3))) * (2 * (D - 1))
                   + J2 * 12 + Y(1, J2) * 40 - Y(2, J2) * 26
                   + (I(2, P(1, 2)) + I(3, P(1, 3))) * (8 * (D - 1))
                   + Y(1, I(1, P(1, 3))) * (-48) + Y(2, I(1, P(1, 3))) * 64 - Y(3, I(1, P(1, 3))) * 20
                   + (I(2, P(1, 3)) * (-24) + I(1, Y(1, I(1, P(1, 3)))) * 28 - I(1, Y(2, I(1, P(1, 3)))) * 14) * (D - 1)
                   - I(1, Y(1, I(1, P(1, 2))) + Y(1, I(2, last))) * (20 * (D - 1)))
    inner = P(1, 3) if var["VI_gamma2_32y"] == "primed" else P(0, 3)
    r["gamma2"] = (Y(1, I(3, P(0, 4))) * (R(1, 2) * (D - 2) ** 2)
                   - Y(1, I(1, P(1, 2)) + I(2, inner)) * 32
                   - (I(2, P(1, 2)) + I(3, P(1, 3))) * (12 * (D - 1))
                   + (I(2, P(1, 3)) * 24 - I(1, Y(1, I(1, P(1, 3)))) * 12) * (D - 1)
                   + Y(1, I(1, P(1, 3))) * 48 - Y(2, I(1, P(1, 3))) * 26)
    r["gamma3"] = ((Y(2, I(2, P(0, 4))) + Y(1, I(3, P(0, 4)))) * (R(1, 2) * (D - 2) ** 2)
                   + Y(1, I(3, P(0, 4))) * (R(1, 2) * (D - 2) ** 3))
    r["delta"] = -I4
    r["eps1"] = (I4 * (R(1, 2) * (D - 2) * 2 * D)
                 + I(1, Y(1, I(2, P(0, 4)))) * (2 * (D - 2))
                 - I(1, Y(2, I(2, P(0, 4)))) * (R(1, 2) * (D - 2))
                 - I(1, Y(1, I(3, P(0, 4)))) * (R(1, 2) * (D - 2) * D)
                 - I(5, P(0, 4)) * (R(1, 4) * (D - 2) ** 3)
                 - I4 * ((D - 2) ** 2) - I4 * ((D - 2) * (D - 1))
                 + (I(3, P(1, 1)) + I(4, P(1, 2)) + I(5, P(1, 3)))
                 + I(2, Y(1, I(1, P(1, 2))) + Y(1, I(2, P(1, 3)))) * 10
                 - (I(3, P(1, 2)) + I(4, P(1, 3))) * 4
                 + I(2, Y(2, I(1, P(1, 3)))) * 7 - I(2, Y(1, I(1, P(1, 3)))) * 14
                 + I(3, P(1, 3)) * 12)
    r["eps2"] = (I(3, P(1, 2)) + I(4, P(1, 3))) * 6 + I(2, Y(1, I(1, P(1, 3)))) * 6 - I(3, P(1, 3)) * 12
    r["eps3"] = Y(1, I(3, P(0, 4))) * (-(D - 2))
    r["zeta"] = I4 + I(5, P(0, 4)) * (R(1, 2) * (D - 2))
    return r


def table_VII(c, X, D, var):
    P, I, Y = _h(c, X)
    D = sp.Integer(D)
    J2 = I(1, P(1, 2)) + I(2, P(1, 3))
    r = {}
    r["gamma1"] = ((I(2, P(1, 2)) + I(3, P(1, 3))) * (8 * (D - 1) ** 2) - J2 * (8 * (D - 1)) + Y(1, J2) * (16 * (D - 1))
                   + Y(1, I(1, P(1, 3))) * (-16 * (D - 1)) + Y(2, I(1, P(1, 3))) * (8 * (D - 1))
                   - I(2, P(1, 3)) * (8 * (D - 1) * (D + 4)) + I(1, Y(1, I(1, P(1, 3)))) * (4 * (D - 1) ** 2))
    r["gamma2"] = ((I(1, P(1, 1)) + I(2, P(1, 2)) + I(3, P(1, 3))) * (4 * (D - 1))
                   - (I(2, P(1, 2)) + I(3, P(1, 3))) * (12 * (D - 1)) + Y(1, J2) * (8 * (D - 1))
                   + Y(2, I(1, P(1, 3))) * (2 * (D - 1)) + I(2, P(1, 3)) * (24 * (D - 1))
                   - I(1, Y(1, I(1, P(1, 3)))) * (12 * (D - 1)))
    r["delta"] = -I(4, P(0, 4))
    sgn = 4 if var["VII_eps1_sign"] == "printed" else -4
    r["eps1"] = (I(4, P(0, 4)) * (-(D - 2) * (D - 1)) + (I(3, P(1, 2)) + I(4, P(1, 3))) * (sgn * (D - 1))
                 + I(3, P(1, 3)) * (4 * (D + 4)) - I(2, Y(1, I(1, P(1, 3)))) * (2 * (D - 1)))
    r["eps2"] = (I(3, P(1, 2)) + I(4, P(1, 3))) * 6 + I(2, Y(1, I(1, P(1, 3)))) * 6 - I(3, P(1, 3)) * 12
    r["eps3"] = Y(1, I(3, P(0, 4))) * (-(D - 2))
    r["zeta"] = I(4, P(0, 4)) * 2 + I(5, P(0, 4)) * (R(1, 2) * (D - 2))
    return r


def table_VIII(c, X, D, var):
    P, I, Y = _h(c, X)
    D = sp.Integer(D)
    J2 = I(1, P(1, 2)) + I(2, P(1, 3))
    r = {}
    r["gamma1"] = ((I(1, P(1, 1)) + I(2, P(1, 2)) + I(3, P(1, 3))) * (2 * (D - 1))
                   - (I(2, P(1, 2)) + I(3, P(1, 3))) * (4 * (D ** 2 - 1))
                   + (J2 * 4 - Y(1, J2) * 2) * (D - 1)
                   + (Y(1, I(1, P(1, 3))) * 8 - Y(2, I(1, P(1, 3))) * 2) * (D - 1)
                   + I(2, P(1, 3)) * (4 * (D - 1) * (D + 4)) - I(1, Y(1, I(1, P(1, 3)))) * (2 * (D - 1) * (D + 4)))
    r["gamma2"] = I(2, P(1, 3)) * (-12 * (D - 1))
    r["delta"] = I(4, P(0, 4)) * R(1, 2)
    r["eps1"] = (I(4, P(0, 4)) * (R(1, 2) * (D - 2) * (D - 1)) + (I(3, P(1, 2)) + I(4, P(1, 3))) * (2 * (D + 1))
                 + I(2, Y(1, I(1, P(1, 3)))) * (D + 4) - I(3, P(1, 3)) * (2 * (D + 4)))
    r["eps2"] = Y(1, I(3, P(0, 4))) * R(1, 2) + I(3, P(1, 3)) * 6
    r["eps3"] = Y(2, I(2, P(0, 4))) * R(1, 2) + Y(1, I(3, P(0, 4))) * (R(1, 2) * (D - 1))
    r["zeta"] = -I(4, P(0, 4)) - I(5, P(0, 4)) * (R(1, 4) * (D - 2))
    return r


# structure label -> (identity table, propagator)
STRUCTURES = {"1a": (table_VI, "A"), "2a": (table_V, "A"), "3a": (table_VII, "A"), "b": (table_VIII, "B"),
              "1c": (table_VI, "C"), "2c": (table_V, "C"), "3c": (table_VII, "C")}

# printed header slots of Tables IX-XIX: operator -> list of (slot label, coefficient label)
HEADERS = {
    "alpha": [("1a", "1a"), ("1c", "1c")],                                            # IX
    "beta1": [("1a", "1a"), ("1c", "1c")],                                            # X
    "beta2": [("1a", "1a"), ("1c", "1c")],                                            # XI
    "gamma1": [(k, k) for k in ("1a", "2a", "3a", "b", "1c", "2c", "3c")],             # XII
    "gamma2": [(k, k) for k in ("1a", "3a", "b", "1c", "3c")],                         # XIII
    "gamma3": [("1a", "1a"), ("1c", "1c")],                                           # XIV
    "delta": [("1a", "1a"), ("3a", "3a"), ("b", "b"), ("1c", "1a"), ("3c", "3c")],    # XV (printed C1a in (1c))
    "eps1": [(k, k) for k in ("1a", "2a", "3a", "b", "1c", "2c", "3c")],               # XVI
    "eps2": [(k, k) for k in ("1a", "3a", "b", "1c", "3c")],                           # XVII
    "eps3": [(k, k) for k in ("1a", "3a", "b", "1c", "3c")],                           # XVIII
    "zeta": [(k, k) for k in ("1a", "2a", "3a", "b", "1c", "2c", "3c")],               # XIX
}


def printed_row(c, D, op, slot, var):
    """Row f_{op(slot)} of Tables IX-XIX as printed (with the switches of `var`)."""
    D_ = sp.Integer(D)
    tab, X = STRUCTURES[slot]
    if op in ("beta1", "beta2") and var.get("X_XI_rows", "printed") == "printed":
        P, I, Y = _h(c, X)
        I4 = I(4, P(0, 4))
        return I4 * (-(D_ - 2) * (D_ - 1)) if op == "beta1" else I4 * (R(1, 2) * (D_ - 2) ** 2)
    # the zeta (2a)/(2c) rows and the absent delta (2a)/(2c) slots of IX-XIX follow the zeta reading
    # of Table V's third row (Table XV has no (2a) slot; Table XIX has (2a) = I^4[F X^(4)])
    v = dict(var, V_third="zeta") if tab is table_V else dict(var, VI_beta="printed") if op in ("beta1", "beta2") else var
    row = tab(c, X, D, v).get(op)
    if op == "gamma2" and slot == "1c" and var["XIII_1c_first"] == "B":
        P, I, Y = _h(c, "C")
        PB = lambda a, b: c.P(a, b, "B")
        row = row - Y(1, I(3, P(0, 4))) * (R(1, 2) * (D_ - 2) ** 2) + Y(1, I(3, PB(0, 4))) * (R(1, 2) * (D_ - 2) ** 2)
    return row
