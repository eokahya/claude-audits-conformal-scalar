"""Which of the pieces dropped by (54) produces which non-falling term (diagnostic, T33).

Purpose
    The simplification (54) of Paper C drops four pieces at once: (u) the time dependence of the tree mode,
    u0(eta')/u0(0) = e^{ik/(Ha')}; (phase) the spatial phase, i.e. sin(kr)/(kr) after the angular
    integration; (k2box) the -k^2/(a^2H^2) part of (47); (lap) the nabla^2 rows of Tables I-III.
    The last three all come from e^{ik.(x'-x)} (the spatial Fourier transform at momentum k); only the sums
      'time piece'    = (u) alone                      (kernel at spatial momentum 0, convolved with e^{-ik eta'})
      'spatial piece' = (phase) + (k2box) + (lap)      (kernel at momentum k, convolved with 1)
    are consistent objects.  The single pieces (phase), (k2box), (lap) are formal splits (diagnostic only).

Modes
    python3 mechanisms.py            printed inputs (first draft): printed Tables I-III, weights 1/144, 1, 1/12
    python3 mechanisms.py corrected  corrected inputs (sequential pass): Tables I' (V5), II' (R, canonical),
                                     III' (canonical), weights -1/36, 1, 1/12

Method
    KExpansionCC(N, keep={...}) with the stated pieces switched on; total non-falling source of each table
    representation, decomposed into a ln a, a, ln^2 a, ln a, 1 per order k^n.

Expected result
    printed inputs (see expected_output/mechanisms.txt): order k^1 only from (u); a ln a and a only from (u)
        and (phase); (k2box) and (lap) only ln a and constants from k^2 on.
    corrected inputs (expected_output/mechanisms_corrected.txt): (54), the time piece, the spatial piece and the
        full calculation all give exactly the k-independent constant of (54) in every representation (no a ln a,
        a, ln^2 a, ln a, no k-dependence); the formal single pieces (phase), (k2box), (lap) give k-dependent
        constants and logs that cancel in the spatial piece.

Runtime: printed about 30 s; corrected about 1 min.
"""
import sys
import sympy as sp
from kexp_cc import KExpansionCC, nonfalling_by_order
import printed_inputs as PI
from derived import decompose, fmt, weight_value

N = 4
CASES = [('(54) [nothing kept]', dict(u=False, phase=False, k2box=False, lap=False)),
         ('only u0(eta\') exact', dict(u=True, phase=False, k2box=False, lap=False)),
         ('only sin(kr)/(kr)', dict(u=False, phase=True, k2box=False, lap=False)),
         ('only -k^2/a^2 of (47)', dict(u=False, phase=False, k2box=True, lap=False)),
         ('only nabla^2 rows', dict(u=False, phase=False, k2box=False, lap=True)),
         ('full (all kept)', dict(u=True, phase=True, k2box=True, lap=True))]
CASES_CORR = [('(54) [nothing kept]', dict(u=False, phase=False, k2box=False, lap=False)),
              ('time piece: u0(eta\') exact only', dict(u=True, phase=False, k2box=False, lap=False)),
              ('spatial piece: phase + k^2 of (47) + nabla^2 rows', dict(u=False, phase=True, k2box=True, lap=True)),
              ('full (all kept)', dict(u=True, phase=True, k2box=True, lap=True)),
              ('formal: only sin(kr)/(kr)', dict(u=False, phase=True, k2box=False, lap=False)),
              ('formal: only -k^2/a^2 of (47)', dict(u=False, phase=False, k2box=True, lap=False)),
              ('formal: only nabla^2 rows', dict(u=False, phase=False, k2box=False, lap=True)),
              ('formal: phase + k^2 of (47), no nabla^2 rows', dict(u=False, phase=True, k2box=True, lap=False))]


def main_printed():
    inp = PI.default_inputs()
    for name, keep in CASES:
        E = KExpansionCC(N, keep=keep)
        tot = 0
        for T, rows in inp['tables'].items():
            wT = weight_value(inp['weights'][T])
            for row in rows:
                tot += E.row_rhs(row, wT)
        nf = nonfalling_by_order(tot, N)
        print(f"=== {name}: total non-falling source (units u0(0,k) H^4/(4pi)^2)")
        for n in range(N + 1):
            print(f"   k^{n}: {fmt(decompose(nf[n]))}")


def main_corrected(NC=6):
    import corrected_inputs as CI
    reps = [('I', 'V5'), ('II', 'R'), ('II', 'canonical'), ('III', 'canonical')]
    print(f"corrected inputs; non-falling source per representation, units kappa^2 u0(0,k) H^4/(4pi)^2, nu included;"
          f" orders k^0..k^{NC}")
    for name, keep in CASES_CORR:
        E = KExpansionCC(NC, keep=keep)
        print(f"=== {name}")
        for (T, rep) in reps:
            tot = sum(E.row_rhs(row, CI.NU[T]) for row in CI.TABLES_CORR[T][rep])
            nf = nonfalling_by_order(tot, NC)
            parts = [f"k^{n}: {fmt(decompose(nf[n]))}" for n in range(NC + 1) if nf[n] != 0]
            print(f"   {T}' [{rep:9s}]: " + ('; '.join(parts) if parts else '0'))


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'corrected':
        main_corrected()
    else:
        main_printed()
