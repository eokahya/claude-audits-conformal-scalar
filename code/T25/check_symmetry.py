"""
check_symmetry.py -- T25: x <-> x' symmetry of every localized row and Total (flat-measure self-adjointness).

Purpose
    Each X f_X is a symmetric kernel: the prefactors of X are symmetric in a <-> a', Box and Lap act on functions
    of y, and the localized parts (Box/H^2)^m (delta^D/a^D) are de Sitter invariant bi-distributions.  A local
    kernel O_x delta^D(x-x') is symmetric iff O equals its flat-measure adjoint.  This script tests that property
    directly (no use of the S-basis relations of T10-5, which hold only when no Q, R structures are present).

Checks
  (A) every row and every Total of derived.assemble() for the printed, corrected (R2) and R3 inputs is
      self-adjoint, including the R2 rows of gamma1 and gamma2, which contain Q1 and R1 and therefore do not
      obey the n <= 4 relations S5 = 2(D-2) S1, S6 = (D-2)[S2 - (D-2) S1] individually;
  (B) structures: S2 alone, S5 alone, S6 alone, R1 alone, Q1 alone are NOT self-adjoint; V[P1] = S1 + (D-2) S2 +
      2(D-2) S5, V[P2] = S2 + (D-2) S6 = H^2 d^mu d_mu, S3, S4 and S7 + ... combinations used by the Totals are;
  (C) the printed Tables VII-IX with the H^3 a d0 column dropped (as printed) are not symmetric.
Method: operators act on phi(tau) exp(i k.x), tau = -eta > 0, a = 1/(H tau), d0 = -d/dtau, Lap -> -k^2;
    O phi = sum_m b_m(tau) phi^(m);  O^dagger psi = sum_m (-d/dtau)^m (b_m psi).  Symbolic D and k^2.
Expected: (A) all self-adjoint; (B), (C) as stated.   Runtime: about 1-2 min.
Run:  python3 check_symmetry.py
"""
import time
import sympy as sp

import derived as DV
import printed_targets as PT

D = sp.Symbol('D')
H = sp.Symbol('H', positive=True)
tau, k2 = sp.symbols('tau k2', positive=True)
phi = sp.Function('phi')
F = phi(tau)
a = 1 / (H * tau)


def d0(e): return -sp.diff(e, tau)
def lap(e): return -k2 * e
def box(e): return -a**-2 * d0(d0(e)) - (D - 2) * H / a * d0(e) + a**-2 * lap(e)
def boxn(e, m):
    for _ in range(m):
        e = box(e)
    return e


S = {
    'S1': lambda e: a**2 * boxn(e, 2), 'S2': lambda e: H**2 * a**2 * box(e), 'S3': lambda e: H**4 * a**2 * e,
    'S4': lambda e: H**2 * lap(e), 'S5': lambda e: H * a * d0(box(e)), 'S6': lambda e: H**3 * a * d0(e),
    'S7': lambda e: lap(box(e)), 'S8': lambda e: a**-2 * lap(lap(e)), 'S9': lambda e: H / a * lap(d0(e)),
    'Q1': lambda e: a / H * d0(boxn(e, 2)), 'Q2': lambda e: 1 / (H * a) * lap(d0(box(e))),
    'Q3': lambda e: a**-3 / H * lap(lap(d0(e))),
    'R1': lambda e: a**2 / H**2 * boxn(e, 3), 'R2': lambda e: lap(boxn(e, 2)) / H**2,
    'R3': lambda e: a**-2 / H**2 * lap(lap(box(e))), 'R4': lambda e: a**-4 / H**2 * lap(lap(lap(e))),
}
MAXD = 6


def coeffs(expr):
    expr = sp.expand(expr)
    out = []
    for m in range(MAXD, -1, -1):
        dm = sp.Derivative(F, (tau, m)) if m > 0 else F
        cm = expr.coeff(dm)
        expr = sp.expand(expr - cm * dm)
        out.append((m, cm))
    assert sp.simplify(expr) == 0, expr
    return out


def adjoint_minus(op):
    Ophi = sp.expand(op(F))
    cs = coeffs(Ophi)
    Odag = sum((-1)**m * sp.diff(cm * F, tau, m) for m, cm in cs)
    return sp.simplify(sp.expand(Ophi - Odag))


def combo(tdict):
    return lambda e: sum(v * S[k](e) for k, v in tdict.items() if v != 0)


def main():
    t0 = time.time()
    ok_all = True
    print('(A) self-adjointness of rows and Totals')
    for name in ('printed', 'corrected', 'R3'):
        res = DV.assemble(DV.variant_inputs(name))
        print('  inputs: %s' % res['label'])
        for X, row in res['rows'].items():
            nz = {k: v for k, v in row.items() if v != 0}
            if not nz:
                continue
            r = adjoint_minus(combo(nz))
            ok_all &= (r == 0)
            print('     %-7s %s' % (X, 'self-adjoint' if r == 0 else 'NOT self-adjoint: %s' % r))
        r = adjoint_minus(combo({k: v for k, v in res['totals'].items() if v != 0}))
        ok_all &= (r == 0)
        print('     %-7s %s' % ('Total', 'self-adjoint' if r == 0 else 'NOT self-adjoint: %s' % r))
    print('(B) single structures and the counterterm vertices')
    for k in ('S2', 'S5', 'S6', 'R1', 'Q1', 'S7'):
        r = adjoint_minus(S[k])
        print('     %-34s %s' % (k, 'self-adjoint' if r == 0 else 'not self-adjoint'))
    vp1 = {'S1': 1, 'S2': D - 2, 'S5': 2 * (D - 2)}
    vp2 = {'S2': 1, 'S6': D - 2}
    for lab, t in (('V[P1] = S1+(D-2)S2+2(D-2)S5', vp1), ('V[P2] = S2+(D-2)S6 = H^2 d^2', vp2),
                   ('S3', {'S3': 1}), ('S4', {'S4': 1}), ('S7 + D S9', {'S7': 1, 'S9': D})):
        r = adjoint_minus(combo(t))
        ok_all &= (r == 0)
        print('     %-34s %s' % (lab, 'self-adjoint' if r == 0 else 'NOT self-adjoint: %s' % r))
    print('(C) printed Tables VII-IX (no H^3 a d0 column)')
    key = {'H4a2': 'S3', 'a2Box2': 'S1', 'H2a2Box': 'S2', 'H2Lap': 'S4', 'Ha_d0Box': 'S5'}
    tot = {key[c]: v for c, v in PT.PRINTED_TOTALS.items()}
    r = adjoint_minus(combo(tot))
    print('     printed Totals of Tables VII-IX: %s' % ('self-adjoint' if r == 0 else 'not self-adjoint'))
    print('ALL ROWS AND TOTALS SELF-ADJOINT' if ok_all else 'SOME CHECK FAILED')
    print('runtime %.0f s' % (time.time() - t0))


if __name__ == '__main__':
    main()
