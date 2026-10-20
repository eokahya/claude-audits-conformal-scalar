"""
derived.py -- task T06: the derived decomposition of F(y) d0^2 d0'^2 A(y)
(Paper A, Table VI) and the function assemble(inputs).

Purpose
    Encodes, step by step, the analytic derivation of the notes (section T06):
      (i)   Eq. (74) with all indices temporal:
               F d0^2 d0'^2 A = d0^2 d0'^2 g + R ,   g = I^4[F A''''] ,
               R = (d0^2 d0'^2 y) J1 + K2 J2 + K3 J3 ;
      (ii)  d0^2 = -a^2 Box - c62 H a d0 + Lap  (from (62)) and its primed copy,
            giving six groups of terms (1)-(6) for d0^2 d0'^2 g, reduced with
            Box' f(y) = Box f(y), Lap' f = Lap f, (I.84), (I.86), (I.88);
      (iii) the multiplicative remainder R is written as
               H^4 [ m^2 P + m n Q + n^2 S ]  (m = a a', n = a^2 + a'^2)
            and n^2 S is turned into gamma2 / eps2 terms with n = m (u - y + 2)
            and Eq. (79).
    assemble(inputs) recomputes the table from an inputs dictionary (default:
    printed_inputs.default_inputs()), so that a corrected input can be propagated.

Equations used (inputs): Paper A (33), (61), (62), (74), (79), (80)-(90);
    KW07 (I.84), (I.86), (I.88), (I.93) (prior-verified).  NOT used: Table VI.

Method
    The y-derivatives entering R are computed here directly from (33) in
    conformal coordinates and re-expressed through a, a', y.

Expected result (run: python3 derived.py)
    Prints the eleven entries (abstract F, A) and their explicit-D forms, and the
    polynomials P, Q, S.  Runtime: a few seconds.
"""
import sympy as sp
from iops import Y, Iy
from printed_inputs import default_inputs, OPS, D, H

a, b = sp.symbols('a b', positive=True)          # b == a'
eta, etap, r = sp.symbols('eta etap r', real=True)


def y_derivatives():
    """d0^i d0'^j y for the eight (i,j) needed, as polynomials in a, b, y (from (33))."""
    A_ = -1/(H*eta); B_ = -1/(H*etap)
    yc = A_*B_*H**2*(r**2 - (eta - etap)**2)
    back = {eta: -1/(H*a), etap: -1/(H*b)}
    out = {}
    for (i, j) in [(1, 0), (0, 1), (2, 0), (0, 2), (1, 1), (2, 1), (1, 2), (2, 2)]:
        e = sp.diff(yc, eta, i, etap, j)
        e = sp.simplify(e.subs(back))
        # eliminate r^2 :  r^2 = y/(a b H^2) + (eta-eta')^2
        r2 = Y/(a*b*H**2) + (-1/(H*a) + 1/(H*b))**2
        e = sp.expand(sp.simplify(e.subs(r**2, r2).subs(r, sp.sqrt(r2))))
        out[(i, j)] = sp.factor(e)
    return out


def mn_project(poly):
    """Symmetric homogeneous degree-4 polynomial in a, b -> (P, Q, S) with
    poly = H^4 [ m^2 P + m n Q + n^2 S ]."""
    p = sp.Poly(sp.expand(poly / H**4), a, b)
    S = p.coeff_monomial(a**4)
    Q = p.coeff_monomial(a**3*b)
    P = p.coeff_monomial(a**2*b**2) - 2*S
    # consistency (symmetry) checks
    assert sp.simplify(p.coeff_monomial(b**4) - S) == 0
    assert sp.simplify(p.coeff_monomial(a*b**3) - Q) == 0
    m, n = a*b, a**2 + b**2
    assert sp.expand(poly - H**4*(m**2*P + m*n*Q + n**2*S)) == 0
    return sp.expand(P), sp.expand(Q), sp.expand(S)


def assemble(inputs=None, F=None, A=None):
    """Return dict {operator name: function of y} for F d0^2 d0'^2 A.

    inputs : dict like printed_inputs.default_inputs()
    F, A   : SymPy expressions in y (default: abstract functions F(y), A(y)).
    Functions are returned with unevaluated Iy(., n) (n-fold integrals, zero
    integration constants for powers; see iops.py).
    """
    if inputs is None:
        inputs = default_inputs()
    if F is None:
        F = sp.Function('F')(Y)
    if A is None:
        A = sp.Function('A')(Y)
    c62 = inputs['c62']
    c2, c1 = inputs['box_fy']
    k84 = inputs['I84']
    c86f, c86l = inputs['I86']
    c88f, c88l = inputs['I88']
    c79I, c79l = inputs['eq79']
    e74 = inputs['eq74']

    dA = lambda k: sp.diff(A, Y, k)
    Fp = sp.diff(F, Y)
    FA4 = F*dA(4)
    g, gp, gpp, Ig = Iy(FA4, 4), Iy(FA4, 3), Iy(FA4, 2), Iy(FA4, 5)
    T = {o: sp.S(0) for o in OPS}

    # ---- groups (1)-(6): d0^2 d0'^2 g ------------------------------------------
    T['alpha'] += g                                           # (1)
    G = c2*gpp + c1*gp                                         # Box g / H^2
    T['beta1'] += c62*c86f*g                                   # (2) via (I.86)
    T['eps1'] += c62*c86l*Iy(G, 1)
    T['delta'] += -g                                           # (3)
    K = k84*gp                                                 # (4): (d0+d0')g = H(a+a') K
    Kp = sp.diff(k84, Y)*gp + k84*gpp
    T['gamma2'] += c62**2/2*K
    T['gamma3'] += c62**2/2*(k84*Kp + c62*k84*gp)
    T['beta2'] += c62**2/2*g
    T['gamma1'] += c62**3*c88f/2*g
    T['eps1'] += c62**3*c88l/2*Ig - c62**2*g
    T['eps3'] += -c62*k84*gp                                   # (5) via (I.88)
    T['eps1'] += -c62*c88f*g
    T['zeta'] += -c62*c88l*Ig
    T['zeta'] += g                                             # (6)

    # ---- remainder R of (74) -----------------------------------------------------
    yd = y_derivatives()
    Y1, Y1p, Y2, Y2p = yd[(1, 0)], yd[(0, 1)], yd[(2, 0)], yd[(0, 2)]
    Y11, Y21, Y12, Y22 = yd[(1, 1)], yd[(2, 1)], yd[(1, 2)], yd[(2, 2)]
    w2, w3 = e74['w2'], e74['w3']
    K2 = w2[0]*Y1*Y12 + w2[1]*Y1p*Y21 + w2[2]*Y2*Y2p + w2[3]*Y11**2
    K3 = w3[0]*Y1*Y1p*Y11 + w3[1]*Y1**2*Y2p + w3[2]*Y1p**2*Y2
    J1 = sum(c*Iy(Fp*dA(k + 1), k + 1) for k, c in enumerate(e74['J1']))
    J2 = sum(c*Iy(Fp*dA(k + 2), k + 1) for k, c in enumerate(e74['J2']))
    J3 = sum(c*Iy(Fp*dA(k + 3), k + 1) for k, c in enumerate(e74['J3']))
    PQS = [mn_project(e74['w4']*Y22), mn_project(K2), mn_project(K3)]
    P = sum(PQS[i][0]*J for i, J in enumerate([J1, J2, J3]))
    Q = sum(PQS[i][1]*J for i, J in enumerate([J1, J2, J3]))
    S = sum(PQS[i][2]*J for i, J in enumerate([J1, J2, J3]))
    T['gamma1'] += P
    T['gamma2'] += Q + (2 - Y)*S + c79I*Iy(S, 1)
    T['eps2'] += c79l*Iy(S, 2)
    return T, {'PQS': PQS, 'K2': K2, 'K3': K3, 'Y22': Y22, 'yd': yd}



def derived_explicit(F=None, A=None):
    """The derived table in the hand-simplified form printed in the notes
    (result box 'Derived Table VI'); compare_tables.py checks that it equals
    assemble(default_inputs())."""
    if F is None:
        F = sp.Function('F')(Y)
    if A is None:
        A = sp.Function('A')(Y)
    R_ = sp.Rational
    dA = lambda k: sp.diff(A, Y, k)
    Fp = sp.diff(F, Y)
    I = Iy
    FA4 = F*dA(4)
    a1, a2, a3 = Fp*dA(1), Fp*dA(2), Fp*dA(3)
    J1 = I(a1, 1) + I(a2, 2) + I(a3, 3)
    J2 = I(a2, 1) + I(a3, 2)
    J3 = I(a3, 1)
    T = {}
    T['alpha'] = I(FA4, 4)
    T['beta1'] = -(D - 2)*(D - 1)*I(FA4, 4)
    T['beta2'] = R_(1, 2)*(D - 2)**2*I(FA4, 4)
    T['gamma1'] = (R_(1, 2)*(D - 2)**3*(D - 1)*I(FA4, 4) + 4*(Y - 2)*J1
                   + (14*Y**2 - 56*Y + 44)*J2 + 8*(Y - 2)*(Y**2 - 4*Y + 6)*J3)
    T['gamma2'] = (R_(1, 2)*(D - 2)**2*Y*I(FA4, 3) + 4*J1 + (8*Y - 16)*J2 + (2*Y**2 - 8*Y + 48)*J3
                   - 12*(D - 1)*(I(a2, 2) + I(a3, 3)) - 12*(D - 1)*I(Y*I(a3, 1), 1) + 24*(D - 1)*I(a3, 2))
    T['gamma3'] = R_(1, 2)*(D - 2)**2*(Y**2*I(FA4, 2) + Y*I(FA4, 3)) + R_(1, 2)*(D - 2)**3*Y*I(FA4, 3)
    T['delta'] = -I(FA4, 4)
    T['eps1'] = ((D - 2)*D*I(FA4, 4) + 2*(D - 2)*I(Y*I(FA4, 2), 1) - R_(1, 2)*(D - 2)*I(Y**2*I(FA4, 2), 1)
                 - R_(1, 2)*(D - 2)*D*I(Y*I(FA4, 3), 1) - R_(1, 4)*(D - 2)**3*I(FA4, 5)
                 - (D - 2)**2*I(FA4, 4) - (D - 2)*(D - 1)*I(FA4, 4))
    T['eps2'] = 6*(I(a2, 3) + I(a3, 4)) + 6*I(Y*I(a3, 1), 2) - 12*I(a3, 3)
    T['eps3'] = -(D - 2)*Y*I(FA4, 3)
    T['zeta'] = I(FA4, 4) + R_(1, 2)*(D - 2)*I(FA4, 5)
    return T

def corrected_outputs():
    """Final corrected T06 results for later tasks (sequential pass).
    Returns the derived Table VI (abstract F, A) built from CORRECTED_INPUTS
    (identical to the printed-input run), the corrected printed rows, and the
    kernel element relating the two."""
    from printed_inputs import corrected_inputs
    T, aux = assemble(corrected_inputs())
    return {
        'table_derived': T,
        'table_printed_corrected': 'printed Table VI with beta1<->beta2 exchanged and '
                                   "F->F' in 'y I^2[F A^(3)]' (gamma1) and 'I^2[F A^(3)]' (gamma2); "
                                   "eps1 coefficient 1/2(D-2)2D = D(D-2)",
        'kernel_f': '4 J1 + (40y-16) J2 + (28y^2-56y+48) J3',
        'kernel_relation': 'gamma2[f] = gamma1[(2-y) f - (D-1)/2 I[f]] + 1/4 eps1[I^2[f]]',
        'beta': {'beta1': '-(D-2)(D-1) I^4[FA^(4)]', 'beta2': '1/2 (D-2)^2 I^4[FA^(4)]'},
    }


if __name__ == '__main__':
    T, aux = assemble()
    print('y-derivatives from (33) [a, b=a\']:')
    for k, v in aux['yd'].items():
        print('  d0^%d d0\'^%d y =' % k, v)
    names = ['Y22 (J1)', 'K2 (J2)', 'K3 (J3)']
    for nm, (P, Q, S) in zip(names, aux['PQS']):
        print(f'  {nm}: P = {sp.factor(P)},  Q = {sp.factor(Q)},  S = {sp.factor(S)}')
    print('\nDerived Table VI (abstract F, A):')
    for o in OPS:
        print(f'  {o:7s}: {sp.collect(sp.expand(T[o]), D)}')

    # sequential pass: corrected inputs (no ledger entry changes a T06 input)
    from printed_inputs import corrected_inputs
    Tc, _ = assemble(corrected_inputs())
    same = all(sp.simplify(Tc[o] - T[o]) == 0 for o in OPS)
    print('\nSEQUENTIAL PASS: assemble(CORRECTED_INPUTS) == assemble(INPUTS):', same)
