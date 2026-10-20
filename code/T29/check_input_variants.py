"""check_input_variants.py -- propagate variants of the inputs through derived.assemble() / late_u1_local().

Variants
  V0  printed inputs, derived operator (c = 1), literal reading L                      [primary result]
  V1  printed operator of C (27) (c_override = 3), reading L
  V2  readings S and R of ln(aa') x operator in C (43), both operators
  V3  the term -6 ln(aa') H^4 of C (43) removed (local_B['H4'] = 0)
  V4  V3 and the opposite sign of the local part of M^2 (local_prefactor = -1)
  V5  interface test for further local terms (G05/G09): the four ln(aa') terms of (43) supplied through
      'extra_local' (general literal rule, coefficient ln(a a')) instead of 'local_B' -> must equal V0;
      plus an example term eps ln^2(aa') H^4 (not of counterterm form).
For each: the non-falling late-time u~1 (times 1/sqrt(2k)), written as
      u~_local ~ (1/sqrt(2k)) {1 - kappa^2 H^2/(2^4 pi^2) [bracket]},  Delta c3 = Delta_c3hat/(16 pi^2),
to be compared with the printed bracket of C (44):  (Delta c4 - 3/4) ln a.

Expected: V0 bracket 6 ln^2 a - (Delta_c3hat + 45/4) ln a.  V4 with c = 1 gives (Delta_c3hat - 3/4) ln a, i.e.
the printed structure of (44) with Delta c4 -> Delta_c3hat = 16 pi^2 Delta c3.  V5: identical to V0.   Runtime: ~3 s.
"""
import sympy as sp
import derived as dv
from printed_inputs import INPUTS, H, eps, Dc3

L = dv.L
Dc3hat = sp.Symbol('Delta_c3hat', real=True)


def bracket(inputs, reading='L', c=1):
    _, u1 = dv.late_u1_local(inputs, reading=reading, c=c)
    return sp.collect(sp.expand(-u1.subs(Dc3, eps*Dc3hat)/(H**2*eps)), L)


if __name__ == '__main__':
    import time
    t0 = time.time()
    print('printed C (44) bracket: (Delta c4 - 3/4) ln a')
    print('V0  printed inputs, c=1, L :', bracket(INPUTS, 'L', 1))
    print('V1  printed operator c=3, L:', bracket(INPUTS, 'L', 3))
    for rd in ('S', 'R'):
        print('V2  reading %s, c=1          :' % rd, bracket(INPUTS, rd, 1))
        print('V2  reading %s, c=3          :' % rd, bracket(INPUTS, rd, 3))
    v3 = dict(INPUTS)
    v3['local_B'] = dict(INPUTS['local_B'])
    v3['local_B']['H4'] = 0
    print('V3  no -6 ln(aa\') H^4, c=1  :', bracket(v3, 'L', 1))
    print('V3  no -6 ln(aa\') H^4, c=3  :', bracket(v3, 'L', 3))
    v4 = dict(v3)
    v4['local_prefactor'] = -1
    b4 = bracket(v4, 'L', 1)
    print('V4  V3 + opposite sign, c=1:', b4, '  (printed structure with Delta c4 -> Delta_c3hat:',
          sp.simplify(b4 - (Dc3hat - sp.Rational(3, 4))*L) == 0, ')')
    print('V4  V3 + opposite sign, c=3:', bracket(v4, 'L', 3))
    # V5: interface for extra local terms
    eta, etap = dv.eta, dv.etap
    lnaa = sp.log(dv.a_of(eta)) + sp.log(dv.a_of(etap))
    v5 = dict(INPUTS)
    v5['local_B'] = {}
    v5['extra_local'] = [(s_, c_*lnaa) for s_, c_ in INPUTS['local_B'].items()]
    same = sp.simplify(bracket(v5, 'L', 1) - bracket(INPUTS, 'L', 1)) == 0
    print('V5  ln(aa\') terms via extra_local (general literal rule) = V0:', same)
    v5b = dict(INPUTS)
    v5b['extra_local'] = [('H4', eps*lnaa**2)]
    print('V5  example extra term eps ln^2(aa\') H^4, c=1:', bracket(v5b, 'L', 1))
    print('runtime %.1f s' % (time.time() - t0))
