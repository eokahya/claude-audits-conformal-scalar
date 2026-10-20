"""derived_rows.py -- the rows derived by the audit (T05-T08), for version (iii) of G01.

(iii-a)  'ledger-corrected printed rows' (what T08 assembled, its variant V5):
          printed Tables IX-XIX with the ledger corrections
            T04-2  C1c, C3c from (60)               T05-2  Table V third row acts with zeta
            T06-1  beta1/beta2 (X, XI already right) T06-2  primes in XII/XIII (1a),(1c)
            T07-1  sign of 4(D-1)(I^3[F'X'']+I^4[F'X''']) in XVI (3a),(3c)
            T08-2  C1c (not C1a) in the (1c) slot of XV; F C^(4) (not F B^(4)) in XIII (1c)
(iii-b)  the audit's own decompositions: Table V as derived in T05 (= printed rows, third row zeta),
          Table VI as derived in T06 (notes T06, result box 'Derived Table VI'; transcribed from
          code/T06/derived.py::derived_explicit), Table VII as derived in T07 (= printed with the eps1
          sign of T07-1), Table VIII as derived in T07 (= printed).  Assembled with the coefficients
          implied by (60).  T06's Table VI differs from the printed one by a kernel element
          (gamma2[f] = gamma1[(2-y) f - (D-1)/2 I[f]] + 1/4 eps1[I^2[f]]), so (iii-b) tests a
          genuinely different decomposition.
"""
import sympy as sp
import printed_tables as PT

R = sp.Rational

CORRECTED = dict(PT.LITERAL, VI_gamma1_last="primed", VI_gamma2_32y="primed", VI_beta="swapped",
                 V_third="zeta", VII_eps1_sign="flipped", XIII_1c_first="C", XV_1c_slot="1c")


def table_VI_T06(c, X, D, var=None):
    P = lambda a, b: c.P(a, b, X)
    I, Y = c.I, c.Y
    D = sp.Integer(D)
    FA4 = P(0, 4)
    I4 = I(4, FA4)
    a1, a2, a3 = P(1, 1), P(1, 2), P(1, 3)
    J1 = I(1, a1) + I(2, a2) + I(3, a3)
    J2 = I(1, a2) + I(2, a3)
    J3 = I(1, a3)
    T = {}
    T["alpha"] = I4
    T["beta1"] = I4 * (-(D - 2) * (D - 1))
    T["beta2"] = I4 * (R(1, 2) * (D - 2) ** 2)
    # gamma1 = 1/2(D-2)^3(D-1) I4 + 4(y-2) J1 + (14y^2-56y+44) J2 + 8(y-2)(y^2-4y+6) J3
    T["gamma1"] = (I4 * (R(1, 2) * (D - 2) ** 3 * (D - 1)) + Y(1, J1) * 4 - J1 * 8
                   + Y(2, J2) * 14 - Y(1, J2) * 56 + J2 * 44
                   + Y(3, J3) * 8 - Y(2, J3) * 48 + Y(1, J3) * 112 - J3 * 96)
    # gamma2 = 1/2(D-2)^2 y I^3[FA4] + 4 J1 + (8y-16) J2 + (2y^2-8y+48) J3
    #          - 12(D-1)(I^2[F'A''] + I^3[F'A''']) - 12(D-1) I[y I[F'A''']] + 24(D-1) I^2[F'A''']
    T["gamma2"] = (Y(1, I(3, FA4)) * (R(1, 2) * (D - 2) ** 2) + J1 * 4 + Y(1, J2) * 8 - J2 * 16
                   + Y(2, J3) * 2 - Y(1, J3) * 8 + J3 * 48
                   - (I(2, a2) + I(3, a3)) * (12 * (D - 1)) - I(1, Y(1, I(1, a3))) * (12 * (D - 1))
                   + I(2, a3) * (24 * (D - 1)))
    T["gamma3"] = (Y(2, I(2, FA4)) + Y(1, I(3, FA4))) * (R(1, 2) * (D - 2) ** 2) + Y(1, I(3, FA4)) * (R(1, 2) * (D - 2) ** 3)
    T["delta"] = -I4
    T["eps1"] = (I4 * ((D - 2) * D) + I(1, Y(1, I(2, FA4))) * (2 * (D - 2)) - I(1, Y(2, I(2, FA4))) * (R(1, 2) * (D - 2))
                 - I(1, Y(1, I(3, FA4))) * (R(1, 2) * (D - 2) * D) - I(5, FA4) * (R(1, 4) * (D - 2) ** 3)
                 - I4 * ((D - 2) ** 2) - I4 * ((D - 2) * (D - 1)))
    T["eps2"] = (I(3, a2) + I(4, a3)) * 6 + I(2, Y(1, I(1, a3))) * 6 - I(3, a3) * 12
    T["eps3"] = Y(1, I(3, FA4)) * (-(D - 2))
    T["zeta"] = I4 + I(5, FA4) * (R(1, 2) * (D - 2))
    return T


DERIVED_TABLES = {"1a": (table_VI_T06, "A"), "2a": (PT.table_V, "A"), "3a": (PT.table_VII, "A"), "b": (PT.table_VIII, "B"),
                  "1c": (table_VI_T06, "C"), "2c": (PT.table_V, "C"), "3c": (PT.table_VII, "C")}
