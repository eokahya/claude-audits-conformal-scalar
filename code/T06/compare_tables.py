"""
compare_tables.py -- T06: entry-by-entry comparison of the derived Table VI with the
printed Table VI (as printed, and corrected: primes restored, beta1 <-> beta2).

Purpose
    Show exactly where printed and derived entries differ, and that the remaining
    differences of the corrected printed table are the kernel element
        K[f] = { gamma2: -f ,  gamma1: (2-y) f - (D-1)/2 I[f] ,  eps1: I^2[f]/4 }
    with  f = 4 J1 + (40y - 16) J2 + (28y^2 - 56y + 48) J3 ,
    J1 = I[F'A'] + I^2[F'A''] + I^3[F'A'''],  J2 = I[F'A''] + I^2[F'A'''],  J3 = I[F'A'''].
    (K[f] sums to zero for every f: check_steps.py (S7).)

Method
    Exact: F = y^p, A = y^q with symbolic p, q and symbolic D; each entry is reduced
    to a sum of powers of y (zero integration constants) and differences are
    simplified coefficient by coefficient.

Expected result
    as printed : beta1, beta2 differ; gamma1, gamma2 differ by more than K[f]
                 (missing primes); eps1 differs by exactly K[f]_eps1;
    corrected  : differences only in gamma1, gamma2, eps1, each equal to the K[f]
                 component (prints 'True' three times), all other entries identical;
    the hand-simplified derived table of the notes equals assemble() (True).
    Runtime ~2-3 min.
"""
import sympy as sp
from iops import Y, evalI, _terms, Iy
from printed_inputs import OPS, D, default_inputs
from derived import assemble, derived_explicit
from printed_targets import printed_table

p, q = sp.symbols('p q')
Fy, Ay = Y**p, Y**q
T, _ = assemble(default_inputs(), Fy, Ay)


def canon(e):
    e = evalI(sp.sympify(e))
    return {s_: c for c, s_ in _terms(e)}


def diff(e1, e2):
    d1, d2 = canon(e1), canon(e2)
    keys = set(d1) | set(d2)
    out = {k: sp.factor(sp.simplify(d1.get(k, 0) - d2.get(k, 0))) for k in keys}
    return {k: v for k, v in out.items() if v != 0}


dA = lambda k: sp.diff(Ay, Y, k)
Fp = sp.diff(Fy, Y)
J1 = Iy(Fp*dA(1), 1) + Iy(Fp*dA(2), 2) + Iy(Fp*dA(3), 3)
J2 = Iy(Fp*dA(2), 1) + Iy(Fp*dA(3), 2)
J3 = Iy(Fp*dA(3), 1)
f = 4*J1 + (40*Y - 16)*J2 + (28*Y**2 - 56*Y + 48)*J3
K = {'gamma2': -f, 'gamma1': (2 - Y)*f - (D - 1)/2*Iy(f, 1), 'eps1': Iy(f, 2)/4}

for primes, swap, lab in [(False, False, 'AS PRINTED'), (True, True, 'CORRECTED (primes + beta swap)')]:
    P = printed_table(Fy, Ay, primes, swap)
    print(f'===== {lab} =====')
    for o in OPS:
        d = diff(P[o], T[o])
        if not d:
            print(f'  {o:7s}: identical')
        else:
            kk = K.get(o)
            isK = (kk is not None) and not diff(P[o], T[o] + kk)
            print(f'  {o:7s}: differs ({len(d)} powers of y)' + (f';  printed - derived == K[f]_{o}: {isK}' if kk is not None else ''))

print('===== hand-simplified derived table (notes) vs assemble() =====')
E = derived_explicit(Fy, Ay)
print('  all entries identical:', all(not diff(E[o], T[o]) for o in OPS))
