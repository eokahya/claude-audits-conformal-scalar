"""check_rep_independence.py -- T33 sequential pass: corrected tables with the full k dependence versus the flat
representation; non-falling terms row by row and in total; the nabla^2 rows.

Purpose
    Everything that (54) drops is kept (u0(eta') = e^{-ik eta'}, sin(kr)/(kr), the k^2 part of (47), all rows incl.
    the nabla^2 rows), for every corrected representation of C Tables I'-III' (corrected_inputs.py):
        I'  : V5, V5b (null combinations, T12)       II' : R (with nabla^2 rows), canonical (T24)
        III': canonical, R3, R2 (with nabla^2 rows) (T26)
    and the source R(a,k) of (C.27') is expanded exactly through k^N (engine of the first draft, kexp_cc.py).
    It is compared with the flat representation (flat_rep.py, closed form exact in k, built from T27's kernel):
    table minus flat = contact terms at x = x', whose source is sum_n (k eta)^n [A_n + B_n ln(mu^2 eta^2)].
    Predictions (notes Sec. 'Representation independence'):
      (P1) every off-diagonal coefficient a^-m k^n (m != n) equals the flat one; no ln a there;
      (P2) on the diagonal (m = n) the ln a coefficient is 2 x (ell coefficient of flat); no ln^2 a;
      (P3) no growing term; the non-falling part (m = 0) is the k-independent constant b0 of the representation,
           i.e. exactly the (54) value (T31: I' V5 161/60, V5b -277/180; II' R -265/6, canonical 5/2;
           III' canonical 0, R3 0, R2 797/72);
      (P4) single rows (and the nabla^2 rows as a group) do have k-dependent non-falling (and, for rows 5-8,
           growing) terms; they cancel in every complete table.

Method
    derived.assemble_corrected (engine exact through a^-3 with ORDER = 3; checked against ORDER = 4 for one table),
    derived.contact_test, flat_rep.series_coeffs.

Expected result: no violation of (P1)-(P3) in any representation; (P4) displayed.
Runtime: about 2-3 min (N = 8).
"""
import sys
import time
import sympy as sp
import derived as DV
from engine_cc import La, a
from kexp_cc import k

N = int(sys.argv[1]) if len(sys.argv) > 1 else 8
M = 3
T31_B0 = {('I', 'V5'): sp.Rational(161, 60), ('I', 'V5b'): sp.Rational(-277, 180),
          ('II', 'R'): sp.Rational(-265, 6), ('II', 'canonical'): sp.Rational(5, 2),
          ('III', 'canonical'): 0, ('III', 'R3'): 0, ('III', 'R2'): sp.Rational(797, 72)}


def fmt_nf(nf):
    if not nf:
        return '0'
    return ', '.join(f"k^{n} ln^{j}a: {sp.expand(v)}" for (j, n), v in sorted(nf.items(), key=lambda t: (t[0][1], t[0][0])))


if __name__ == '__main__':
    t0 = time.time()
    print(f"T33 sequential pass: corrected tables, full k dependence through k^{N}; coefficients a^-m (ln a)^j k^n,"
          f" m <= {M}; units kappa^2 u0(0,k) H^4/(4pi)^2, nu included, H = 1")
    res = DV.assemble_corrected(N=N, order=3, M=M)
    fl = DV.flat_reference(N, M)
    print(f"[assembled in {time.time()-t0:.0f} s]")
    allok = True
    print("=== (P1)-(P3): totals of every representation versus the flat representation ===")
    for key in res:
        T, rep = key
        sec = DV.SECTOR[T]
        tot = res[key]['total']
        bad, diag = DV.contact_test(tot, fl[sec] if sec else {}, N, M)
        nf, gr = DV.nonfalling(tot)
        b0 = nf.get((0, 0), 0)
        ok = (not bad) and (not gr) and set(nf) <= {(0, 0)} and sp.simplify(b0 - T31_B0[key]) == 0
        allok &= ok
        print(f"Table {T}' [{rep}]: violations {len(bad)}; growing terms {len(gr)}; non-falling part: {fmt_nf(nf)}"
              f"  (T31 (54) constant {T31_B0[key]}) -> {'OK' if ok else 'FAIL'}")
        for b in bad[:5]:
            print("      ", b)
        print("      diagonal (contact) coefficients a^-n k^n: " +
              "; ".join(f"n={n}: {d['table_const']}" + (f" {d['table_ln_a']} ln a" if d['table_ln_a'] != 0 else '')
                        for n, d in sorted(diag.items())))
    print("=== off-diagonal coefficients (representation independent) a^-2 k^n and a^-3 k^n, n != m ===")
    for sec in ('kinetic', 'cross'):
        print(f"   {sec}: a^-2: " + "; ".join(f"k^{n}: {fl[sec].get((2, n), 0)}" for n in range(N + 1) if n != 2)
              + "\n            a^-3: " + "; ".join(f"k^{n}: {fl[sec].get((3, n), 0)}" for n in range(N + 1) if n != 3))
    print("=== (P4) single rows: non-falling (a^0) and growing terms, k^0..k^3 ===")
    for key in [('II', 'R'), ('II', 'canonical'), ('III', 'canonical'), ('III', 'R2'), ('I', 'V5')]:
        T, rep = key
        print(f"--- Table {T}' [{rep}]")
        for lab, ct in zip(res[key]['labels'], res[key]['rows']):
            nf, gr = DV.nonfalling(ct)
            nf3 = {kk: v for kk, v in nf.items() if kk[1] <= 3}
            gr3 = {kk: v for kk, v in gr.items() if kk[2] <= 3}
            gtxt = ', '.join(f"k^{n} a^{-m} ln^{j}a: {v}" for (m, j, n), v in sorted(gr3.items(), key=lambda t: (t[0][2], t[0][0], t[0][1])))
            print(f"   {lab:34s} growing: {gtxt if gtxt else '-'}")
            print(f"   {'':34s} a^0    : {fmt_nf(nf3)}")
    print("=== (P4) nabla^2 rows as a group versus the other rows (non-falling part, all n <= N) ===")
    for key in [('II', 'R'), ('III', 'R2'), ('I', 'V5'), ('I', 'V5b')]:
        T, rep = key
        lap_nf, oth_nf = {}, {}
        import corrected_inputs as CI
        for row, ct in zip(CI.TABLES_CORR[T][rep], res[key]['rows']):
            nf, gr = DV.nonfalling(ct)
            tgt = lap_nf if row[3] > 0 else oth_nf
            for kk, v in nf.items():
                tgt[kk] = sp.expand(tgt.get(kk, 0) + v)
        lap_nf = {kk: v for kk, v in lap_nf.items() if v != 0}
        oth_nf = {kk: v for kk, v in oth_nf.items() if v != 0}
        summ = {kk: sp.simplify(lap_nf.get(kk, 0) + oth_nf.get(kk, 0)) for kk in set(lap_nf) | set(oth_nf)}
        summ = {kk: v for kk, v in summ.items() if v != 0}
        print(f"   Table {T}' [{rep}]  nabla^2 rows: {fmt_nf(lap_nf)}")
        print(f"   {'':22s} other rows  : {fmt_nf(oth_nf)}")
        print(f"   {'':22s} sum         : {fmt_nf(summ)}")
    # engine-order check for one table
    r4 = DV.assemble_corrected(N=4, order=4, M=M, reps=[('II', 'canonical')])[('II', 'canonical')]['total']
    r3 = {kk: v for kk, v in res[('II', 'canonical')]['total'].items() if kk[2] <= 4}
    dif = {kk: sp.simplify(r4.get(kk, 0) - r3.get(kk, 0)) for kk in set(r4) | set(r3)}
    dif = {kk: v for kk, v in dif.items() if v != 0}
    print(f"=== engine ORDER = 4 versus ORDER = 3 (Table II' canonical, k^0..k^4, a^-m with m <= 3): differences {dif if dif else 'NONE'}")
    allok &= not dif
    print("ALL PREDICTIONS (P1)-(P3) CONFIRMED" if allok else "SOME PREDICTION FAILED")
    print(f"[runtime {time.time()-t0:.0f} s]")
