"""
printed_inputs.py -- every printed input of Paper A (arXiv:1409.7753v2) used by
task T07, as sympy objects, with its source.  Also the printed TARGETS
(Tables VII and VIII), kept in a separate dictionary: they are used only for
comparison, never in the derivation (derived.py does not import them).

Inputs (all from arXiv:1409.7753v2, read from the rendered page images):
  (A.62)  Box = -a^-2 d0^2 - (D-2) H a^-1 d0 + a^-2 nabla^2          -> 'eq62_c' = D-2
  (A.68)  I[f](y) = int^y dy' f(y')                                    (convention: pure powers)
  (A.74)  F d_rho d_sig d'_alp d'_bet A = d d d' d' I^4[F A''''] + d^4y {I[F'A']+I^2[F'A'']+I^3[F'A''']}
           + (2 y_(rho y_sig)alp bet + 2 y_(alp y_bet)rho sig + y_rho sig y_alp bet + 2 y_rho(alp y_bet)sig)
             {I[F'A'']+I^2[F'A''']}
           + (4 y_(rho y_sig)(alp y_bet) + y_rho y_sig y_alp bet + y_alp y_bet y_rho sig) I[F'A''']
          -> 'eq74_lead' = 1, 'eq74_J1' = (1,1,1), 'eq74_K2' = (1,1), 'eq74_K3' = (1,),
             'eq74_w2' = (2,2,1,2), 'eq74_w3' = (4,1,1)
  (A.76)  d_i y = 2H^2 a a' Dx_i, d_i d_j y = 2 H^2 a a' eta_ij, nabla^2 y = 2H^2 a a'(D-1)  (used in common.lap)
  (A.79)  a a' H^2 |Dx|^2 f = -(1/2)(D-1) I[f] - (nabla.nabla'/(4 a a' H^2)) I^2[f]
          (nabla.nabla' = -nabla^2 on functions of Dx) -> 'eq79' = (-(D-1)/2, 1/4)
  (A.80)-(A.90) external operators (implemented in common.op_apply).
  (A.33)  y = a a' H^2 [|Dx|^2 - (|eta-eta'| - i eps)^2]   (used for d0 y etc.; spacelike, eps -> 0)
"""
import sympy as sp
from common import D

R = sp.Rational

PRINTED_INPUTS = {
    'D': D,
    'eq62_c': D - 2,                      # (A.62), coefficient of -H a^{-1} d0
    'eq74_lead': 1,                       # (A.74) coefficient of d d d' d' I^4[F A'''']
    'eq74_J1': (1, 1, 1),                 # (A.74) I[F'A'] + I^2[F'A''] + I^3[F'A''']
    'eq74_K2': (1, 1),                    # (A.74) I[F'A''] + I^2[F'A''']
    'eq74_K3': (1,),                      # (A.74) I[F'A''']
    'eq74_w2': (2, 2, 1, 2),              # (A.74) weights of the four y-structures multiplying K2
    'eq74_w3': (4, 1, 1),                 # (A.74) weights of the three y-structures multiplying K3
    'eq79': (-(D - 1) / 2, R(1, 4)),      # (A.79): u f = r1 I[f] + r2 (nabla^2/(H^2 a a')) I^2[f]
}

# --------------------------------------------------------------------------
# Printed TARGETS (comparison only).  Rows are callables row(ctx) -> expr.
# Notation: ctx.F, ctx.A (A stands for B in Table VIII), I = ctx.I, d = ctx.d
# Source: arXiv:1409.7753v2, p. 21 (Tables VII and VIII), checked against the
# 400-dpi rendering.
# --------------------------------------------------------------------------
def _parts(c):
    F, A, I, d, y, Dv = c.F, c.A, c.I, c.d, c.y, c.D
    Fp = d(F)
    A1, A2, A3, A4 = d(A, 1), d(A, 2), d(A, 3), d(A, 4)
    return F, Fp, A1, A2, A3, A4, I, y, Dv


def VII_gamma1(c):
    F, Fp, A1, A2, A3, A4, I, y, D = _parts(c)
    return (8*(D-1)**2*(I(Fp*A2, 2) + I(Fp*A3, 3)) - 8*(D-1)*(I(Fp*A2) + I(Fp*A3, 2))
            + 16*(D-1)*y*(I(Fp*A2) + I(Fp*A3, 2)) + (-16*(D-1)*y + 8*(D-1)*y**2)*I(Fp*A3)
            - 8*(D-1)*(D+4)*I(Fp*A3, 2) + 4*(D-1)**2*I(y*I(Fp*A3)))


def VII_gamma2(c):
    F, Fp, A1, A2, A3, A4, I, y, D = _parts(c)
    return (4*(D-1)*(I(Fp*A1) + I(Fp*A2, 2) + I(Fp*A3, 3)) - 12*(D-1)*(I(Fp*A2, 2) + I(Fp*A3, 3))
            + 8*(D-1)*y*(I(Fp*A2) + I(Fp*A3, 2)) + 2*(D-1)*y**2*I(Fp*A3) + 24*(D-1)*I(Fp*A3, 2)
            - 12*(D-1)*I(y*I(Fp*A3)))


def VII_delta(c):
    F, Fp, A1, A2, A3, A4, I, y, D = _parts(c)
    return -I(F*A4, 4)


def VII_eps1(c):
    F, Fp, A1, A2, A3, A4, I, y, D = _parts(c)
    return (-(D-2)*(D-1)*I(F*A4, 4) + 4*(D-1)*(I(Fp*A2, 3) + I(Fp*A3, 4)) + 4*(D+4)*I(Fp*A3, 3)
            - 2*(D-1)*I(y*I(Fp*A3), 2))


def VII_eps2(c):
    F, Fp, A1, A2, A3, A4, I, y, D = _parts(c)
    return 6*(I(Fp*A2, 3) + I(Fp*A3, 4)) + 6*I(y*I(Fp*A3), 2) - 12*I(Fp*A3, 3)


def VII_eps3(c):
    F, Fp, A1, A2, A3, A4, I, y, D = _parts(c)
    return -(D-2)*y*I(F*A4, 3)


def VII_zeta(c):
    F, Fp, A1, A2, A3, A4, I, y, D = _parts(c)
    return 2*I(F*A4, 4) + R(1, 2)*(D-2)*I(F*A4, 5)


def VIII_gamma1(c):
    F, Fp, A1, A2, A3, A4, I, y, D = _parts(c)
    return (2*(D-1)*(I(Fp*A1) + I(Fp*A2, 2) + I(Fp*A3, 3)) - 4*(D**2-1)*(I(Fp*A2, 2) + I(Fp*A3, 3))
            + (4-2*y)*(D-1)*(I(Fp*A2) + I(Fp*A3, 2)) + (8*(D-1)*y - 2*(D-1)*y**2)*I(Fp*A3)
            + 4*(D-1)*(D+4)*I(Fp*A3, 2) - 2*(D-1)*(D+4)*I(y*I(Fp*A3)))


def VIII_gamma2(c):
    F, Fp, A1, A2, A3, A4, I, y, D = _parts(c)
    return -12*(D-1)*I(Fp*A3, 2)


def VIII_delta(c):
    F, Fp, A1, A2, A3, A4, I, y, D = _parts(c)
    return R(1, 2)*I(F*A4, 4)


def VIII_eps1(c):
    F, Fp, A1, A2, A3, A4, I, y, D = _parts(c)
    return (R(1, 2)*(D-2)*(D-1)*I(F*A4, 4) + 2*(D+1)*(I(Fp*A2, 3) + I(Fp*A3, 4))
            + (D+4)*I(y*I(Fp*A3), 2) - 2*(D+4)*I(Fp*A3, 3))


def VIII_eps2(c):
    F, Fp, A1, A2, A3, A4, I, y, D = _parts(c)
    return R(1, 2)*y*I(F*A4, 3) + 6*I(Fp*A3, 3)


def VIII_eps3(c):
    F, Fp, A1, A2, A3, A4, I, y, D = _parts(c)
    return R(1, 2)*y**2*I(F*A4, 2) + R(1, 2)*(D-1)*y*I(F*A4, 3)


def VIII_zeta(c):
    F, Fp, A1, A2, A3, A4, I, y, D = _parts(c)
    return -I(F*A4, 4) - R(1, 4)*(D-2)*I(F*A4, 5)


PRINTED_TABLES = {
    'VII': {'gamma1': VII_gamma1, 'gamma2': VII_gamma2, 'delta': VII_delta, 'eps1': VII_eps1,
            'eps2': VII_eps2, 'eps3': VII_eps3, 'zeta': VII_zeta},
    'VIII': {'gamma1': VIII_gamma1, 'gamma2': VIII_gamma2, 'delta': VIII_delta, 'eps1': VIII_eps1,
             'eps2': VIII_eps2, 'eps3': VIII_eps3, 'zeta': VIII_zeta},
}
# Printed title of Table VIII: "For F(y) nabla^2 (d0 d0'^2) B(y)"; (A.66) has F nabla^2 d0 d0' B.
PRINTED_TITLE_VIII = 'F(y) nabla^2 (d0 d0prime^2) B(y)'


# --------------------------------------------------------------------------
# Sequential pass: corrected inputs.  No entry of the corrections ledger
# (T01-T06, T09, T10, T13-T15) changes an input of T07: (A.33), (A.61), (A.62),
# (A.68), (A.74), (A.76), (A.79) and the operators (A.80)-(A.90) were confirmed
# as printed (T02, T05; (A.74), (A.79) re-verified in check_inputs.py).  T05-3
# (Table XV caption) and T05-4 (Table XIV caption) concern captions only; the
# operator definitions (A.85), (A.86) used here are the printed ones.
# The corrected C1c, C3c of ledger T04-2 are not inputs of the identity tables;
# they enter only the downstream check propagation_xvi.py.
# --------------------------------------------------------------------------
CORRECTED_INPUTS = dict(PRINTED_INPUTS)


def corrected_inputs():
    return dict(CORRECTED_INPUTS)
