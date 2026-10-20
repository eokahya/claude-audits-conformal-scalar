"""
check_printed_table.py -- T06: pointwise test of the PRINTED Table VI and of variants.

Purpose
    Test  F d0^2 d0'^2 A == sum_X X[f_X]  for Paper A Table VI (printed_targets.py)
    as printed and with the candidate corrections
        (P) primes restored  (F A^(3) -> F' A^(3) in gamma1 and gamma2),
        (S) beta1 <-> beta2 exchanged,
    and all four combinations.

Method
    As check_derived_table.py (checklib.py, brute force in explicit coordinates,
    30 digits): F = y^p, A = y^q, generic rational p, q; D = 4, 5 (Cartesian) and
    D = 437/100 (radial).

Expected result
    Only the variant with BOTH corrections passes (rel. diff < 1e-25); the
    others fail with O(1) relative differences.  The alternative reading
    1/2 (D-2)^2 D of the eps1 coefficient fails at D = 5 and D = 4.37 (it agrees
    with (D-2) D at D = 4, where (D-2)/2 = 1).  Runtime ~2 min.
"""
import sympy as sp
from iops import Y
from printed_targets import printed_table
from printed_inputs import D
from checklib import make_frame, residual

R = sp.Rational
cases = [(4, 'cart', 0), (5, 'cart', 3), (R(437, 100), 'radial', 4)]
pq = [(-R(83, 100), R(29, 100)), (R(31, 17), -R(45, 23))]
for primes in (False, True):
    for swap in (False, True):
        tag = f'primes restored={primes!s:5s}, beta1<->beta2={swap!s:5s}'
        oks = []
        for (p, q) in pq:
            for Dv, mode, seed in cases:
                Fy, Ay = Y**p, Y**q
                T = {k: sp.sympify(v).subs(D, Dv) for k, v in printed_table(Fy, Ay, primes, swap).items()}
                fr = make_frame(Dv, mode, seed)
                lhs, rhs, _ = residual(T, Fy, Ay, fr)
                rel = abs(lhs - rhs)/abs(lhs)
                oks.append(rel < 1e-25)
                print(f'  [{tag}] p={p}, q={q}, D={Dv}: rel.diff = {sp.N(rel, 4)}')
        print(f'{tag}:  {"PASS" if all(oks) else "FAIL"}\n')

# alternative reading of '1/2 (D-2) 2D' in eps1 as 1/2 (D-2)^2 D, with both other corrections
oks = []
for (p, q) in pq:
    for Dv, mode, seed in cases:
        Fy, Ay = Y**p, Y**q
        T = {k: sp.sympify(v).subs(D, Dv) for k, v in printed_table(Fy, Ay, True, True, 'squared').items()}
        lhs, rhs, _ = residual(T, Fy, Ay, make_frame(Dv, mode, seed))
        rel = abs(lhs - rhs)/abs(lhs)
        oks.append(rel < 1e-25)
        print(f'  [eps1 read as 1/2(D-2)^2 D, primes+swap] p={p}, q={q}, D={Dv}: rel.diff = {sp.N(rel, 4)}')
print(f'eps1 read as 1/2(D-2)^2 D (with both corrections): {"PASS" if all(oks) else "FAIL"}')
