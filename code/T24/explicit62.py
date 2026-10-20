"""explicit62.py -- T24 helper (sequential pass): the kinetic 3-point kernel of Paper B (62) at D = 4 and x != x',
computed in EXPLICIT conformal coordinates (eta, eta', r), r = |x_vec - x_vec'|, with H = 1.

This is a second, independent implementation of the direct kernel of canon.py: no variables a, a', y and no
chain rule in y; plain sympy differentiation in (eta, eta', r).  Spatial structure: every vector that occurs
is radial, Dx_i S(eta, eta', r) (class V), with
      d_i S = Dx_i S_r / r,   d'_i S = -Dx_i S_r / r,   d_i (Dx_i S) = (D-1) S + r S_r,   d'_i (Dx_i S) = -(...),
      Lap S = S_rr + (D-2) S_r / r.
Propagators (units N = H^2/(16 pi^2)):  a = -1/eta,  y = (r^2 - (eta-eta')^2)/(eta eta'),
      i Delta_cf = (aa') 4/y = 4/(r^2 - (eta-eta')^2)   (flat),   B = C = 4/y,
      i Delta_A = 4/y - 2 ln(y/4) - 1 + 2 ln(aa'),   aa' = 1/(eta eta').
Kernel / kappa^2 (units N^2 = Table VI units) = 3 T2[A] - T1[A] - T3[A] - T4[A] + T5[B] + T6[B] + T7[B] + T8[B] - 4 T9[C]
(coefficients of (62) at D = 4: C_A = 3, C_C = 4; definition sign of B (13)).
"""
import sympy as sp

eta, etap, r = sp.symbols('eta etap r')
DIM = 4


class V:
    def __init__(self, S):
        self.S = S


def d0(X):
    return V(sp.diff(X.S, eta)) if isinstance(X, V) else sp.diff(X, eta)


def d0p(X):
    return V(sp.diff(X.S, etap)) if isinstance(X, V) else sp.diff(X, etap)


def grad(S):
    return V(sp.diff(S, r)/r)


def gradp(S):
    return V(-sp.diff(S, r)/r)


def div(X):
    return (DIM - 1)*X.S + r*sp.diff(X.S, r)


def divp(X):
    return -div(X)


def lap(S):
    return div(grad(S))


yexp = (r**2 - (eta - etap)**2)/(eta*etap)
Phi = 4/(r**2 - (eta - etap)**2)
A_full = 4/yexp - 2*sp.log(yexp/4) - 1 + 2*sp.log(1/(eta*etap))
B_full = 4/yexp


def nine_terms(P):
    lapPhi = lap(Phi)
    d00 = d0(d0p(Phi))
    g3 = grad(d0p(Phi))
    g4 = gradp(d0(Phi))
    t = {1: -lap(P*(-lapPhi)), 2: d0(d0p(P*d00)), 3: div(V(d0p(P*g3.S))), 4: d0(divp(V(P*g4.S))),
         5: d0(d0p(P*(-lapPhi))), 6: div(V(d0p(P*g4.S))), 7: d0(divp(V(P*g3.S))), 8: -lap(P*d00)}
    t[9] = t[2]
    return t


def kernel_expr():
    tA = nine_terms(A_full)
    tB = nine_terms(B_full)
    return 3*tA[2] - tA[1] - tA[3] - tA[4] + tB[5] + tB[6] + tB[7] + tB[8] - 4*tB[9]


def kernel_value(expr, eta0, etap0, r0, prec=40):
    return sp.N(expr.subs({eta: eta0, etap: etap0, r: r0}), prec)
