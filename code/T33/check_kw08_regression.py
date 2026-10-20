"""Regression test of the adapted k-expansion code (kexp_cc.py) against the verified KW08 result.

Purpose
    kexp_cc.py was adapted from the prior audit's kexp.py (KW08, minimally coupled scalar).  Switching the
    tree-mode ratio back to the MMC one, (1 - i w) e^{i w}, and the prefactor back to 1/a^4 must reproduce
    the prior, verified per-row non-falling coefficients (prior audit, code/09_schwinger_keldysh,
    expected_output/kexp_N4.txt, Table-X convention) exactly.  This tests the parts of kexp_cc.py that do
    not depend on the CC physics: the double expansion in w and (kr)^2, the operator D_k, the row assembly.

Method
    The 13 rows of the corrected KW08 Table 1 (copied verbatim from the prior rows.py) are fed to
    KExpansionCC(4, tree_mode='MMC'); the result of term() (prefactor a^(p-2)) is multiplied by a^-2.

Expected result
    'difference' = 0 for every row and order k^0..k^4; non-falling total 0 at every order.

Runtime: about 20 s.
"""
import sympy as sp
from kexp_cc import KExpansionCC, nonfalling_by_order, k
from engine_cc import La, a

R = sp.Rational
# corrected KW08 Table 1 (prior audit rows.py, verbatim), converted to the 6-tuple format (no ln(aa'))
KW08_ROWS = [
    ("(aa')^4 Box^3/H^2",             [(4, 4)],          3, 0, {'lnx/x': R(-1, 3)}),
    ("(aa')^4 Box^2",                 [(4, 4)],          2, 0, {'lnx/x': R(26, 3), '1/x': R(38, 3), 'ln2x': -6, 'lnx': -18}),
    ("(aa')^4 H^2 Box",               [(4, 4)],          1, 0, {'lnx/x': -6, '1/x': 4, 'lnx': -4}),
    ("(aa')^4 H^4",                   [(4, 4)],          0, 0, {'lnx/x': 4, '1/x': 18, 'lnx': -108, 'const': -120}),
    ("(aa')^3(a^2+a'^2) Box^3/H^2",   [(5, 3), (3, 5)],  3, 0, {'lnx/x': R(1, 6)}),
    ("(aa')^3(a^2+a'^2) Box^2",       [(5, 3), (3, 5)],  2, 0, {'lnx/x': R(-1, 3), '1/x': R(1, 6)}),
    ("(aa')^3(a^2+a'^2) H^2 Box",     [(5, 3), (3, 5)],  1, 0, {'lnx/x': R(-2, 3), '1/x': 5, 'lnx': -18}),
    ("(aa')^3(a^2+a'^2) H^4",         [(5, 3), (3, 5)],  0, 0, {'lnx/x': R(4, 3), '1/x': R(-32, 3), 'const': 18}),
    ("(aa')^3 H^2 Lap",               [(3, 3)],          0, 1, {'lnx/x': R(-2, 3), '1/x': -16, 'lnx': 84, 'xlnx': -48, 'x': 96}),
    ("(aa')^3 Lap Box",               [(3, 3)],          1, 1, {'lnx/x': R(1, 3)}),
    ("(aa')^2(a^2+a'^2) H^2 Lap",     [(4, 2), (2, 4)],  0, 1, {'lnx/x': R(-7, 3), '1/x': R(11, 2), 'lnx': -12, 'xlnx': 48, 'x': 12}),
    ("(aa')^2(a^2+a'^2) Lap Box",     [(4, 2), (2, 4)],  1, 1, {'lnx/x': R(-17, 6), '1/x': R(-49, 6), 'ln2x': 4, 'lnx': 10, 'xlnx': 12}),
    ("(aa')^2 Lap^2",                 [(2, 2)],          0, 2, {'lnx': R(34, 3), 'xlnx': -40, 'x2lnx': 24, 'x2': -36}),
]
L = La
# prior expected_output/kexp_N4.txt (Table-X convention), transcribed
PRIOR = {
    0: {}, 1: {0: -18}, 2: {0: 2},
    3: {0: 27 - 18*L, 2: R(-18, 5), 3: -2*sp.I, 4: R(27, 35)},
    4: {0: -2*L**2/3 + 14*L/3 - R(325, 27) + 4*sp.pi**2/9, 2: R(22, 27) - 2*L/9, 3: 2*sp.I*(23 - 6*L)/81,
        4: L/15 - R(239, 900)},
    5: {0: 2*L**2/3 - 14*L/3 - 4*sp.pi**2/9 + R(109, 27), 2: 2*L/9 - R(22, 27), 3: 2*sp.I*(6*L - 23)/81,
        4: R(239, 900) - L/15},
    6: {0: 2*L**2/3 + 14*L/3 - 4*sp.pi**2/9 + R(250, 27), 2: 2*L/9 + R(20, 27), 3: 2*sp.I*(6*L + 19)/81,
        4: -L/15 - R(181, 900)},
    7: {0: -2*L**2/3 + 40*L/3 - R(331, 27) + 4*sp.pi**2/9, 2: R(61, 27) - 2*L/9, 3: 4*sp.I*(31 - 3*L)/81,
        4: L/15 - R(629, 900)},
    8: {2: R(-2, 5), 4: R(-3, 35)},
    9: {},
    10: {2: 4*a/15 - 1, 4: 12*a/175 - R(1, 5)},
    11: {2: 2 - 4*a/15, 4: R(2, 5) - 12*a/175},
    12: {4: R(1, 70)},
}

if __name__ == '__main__':
    N = 4
    E = KExpansionCC(N, tree_mode='MMC')
    tot = 0
    worst = 0
    for i, (lab, mono, nb, nl, cf) in enumerate(KW08_ROWS):
        r = sp.expand(E.row_rhs((lab, mono, nb, nl, cf, {}))/a**2)       # a^(p-2) -> a^(p-4)
        tot += r
        nf = nonfalling_by_order(r, N)
        for n in range(N + 1):
            d = sp.simplify(nf[n] - PRIOR[i].get(n, 0))
            worst = max(worst, 0 if d == 0 else 1)
            print(f"[{i:2d}] {lab:30s} k^{n}: ours = {sp.simplify(nf[n])}   difference = {d}")
    nf = nonfalling_by_order(tot, N)
    print("non-falling total per order:", [sp.simplify(nf[n]) for n in range(N + 1)])
    print("ALL ROWS AGREE WITH THE PRIOR KW08 RESULT" if worst == 0 else "MISMATCH")
