"""check_pairing.py -- T31 sequential pass: pairing of the late-time table constants with the local d3 terms.

Purpose
    Under (54) (u0(eta') -> u0(0,k), no phase) every local term of the self-mass except H^4 a^2 delta^4 gives a
    zero source (its derivatives act on a constant), and + i kappa^2 d3 (H^4 a^2/16 pi^2) delta^4 gives the constant
    source d3 (units u0(0,k) H^4/(4 pi)^2).  The rows without nabla^2 of a corrected table give a constant c_rep
    (check_corrected.py); the nabla^2 rows give exactly 0.  Hence the complete regulated (pre-counterterm) self-mass
    of each sector gives the source d3[booking] + c_rep under (54), which must not depend on the booking:
      kinetic sector (T23 + T24): shift symmetry phi~ -> phi~ + const (T23 (6)) makes the total EXACTLY 0;
      cross sector (T25 + T26)  : R2 and R3 bookings must give the same total;
      Paper A (T11 + T12)       : bookings V5 and V5b must give the same total (T11's d3 plus the S3 part h3 of
                                  the hidden local content of Table I', which (54) probes).
    This tests T31's source rule and engine together with the upstream local parts and their pairing.
Inputs: c_rep from check_corrected.evaluate (T31 engine); d3 from corrected_inputs.LOCAL_D3 (T11, T23, T25).
Expected result: kinetic total 0; cross totals equal (-5/3); A totals equal (1/3).
Runtime: about 3 s.
"""
import sympy as sp
import check_corrected as C
import corrected_inputs as CI

if __name__ == '__main__':
    W2 = sp.expand(C.w2_pair_routeA().subs(sp.log(C.a), C.La))
    nu = {k: sp.nsimplify(v.subs(CI.D, 4)) for k, v in CI.NU_CORR.items()}
    c = {}
    for (t, rep) in CI.LOCAL_D3:
        c[(t, rep)] = C.evaluate(t, rep, nu[t], W2, verbose=False)[0]
    c[('II', 'canonical')] = C.evaluate('II', 'canonical', nu['II'], W2, verbose=False)[0]
    c[('III', 'canonical')] = C.evaluate('III', 'canonical', nu['III'], W2, verbose=False)[0]
    print("constant late-time sources (units u0(0,k) H^4/(4pi)^2), regulated self-mass, under (54):")
    tot = {}
    for k, d3 in CI.LOCAL_D3.items():
        tot[k] = sp.nsimplify(d3 + c[k])
        print(f"   Table {k[0]}' [{k[1]:4s}]: local d3 = {str(d3):>8}   table constant = {str(c[k]):>8}   sum = {tot[k]}")
    ok_kin = tot[('II', 'R')] == 0
    ok_x = tot[('III', 'R2')] == tot[('III', 'R3')]
    ok_A = tot[('I', 'V5')] == tot[('I', 'V5b')]
    print(f"kinetic (shift symmetry): total = {tot[('II', 'R')]}  -> {'OK' if ok_kin else 'FAIL'}")
    print(f"cross: R2 total = {tot[('III', 'R2')]}, R3 total = {tot[('III', 'R3')]}  -> {'OK' if ok_x else 'FAIL'}")
    print(f"Paper A: V5 total = {tot[('I', 'V5')]}, V5b total = {tot[('I', 'V5b')]}  -> {'OK' if ok_A else 'FAIL'}")
    # consequences (information for T24, T32, G09)
    d3_canon_kin = -c[('II', 'canonical')]
    print(f"implied local d3 paired with the canonical Table II' (shift symmetry): {d3_canon_kin}"
          f"  (contact content of canonical minus rep R in the S3 direction: {c[('II', 'canonical')] - c[('II', 'R')]})")
    print(f"S3 part of the hidden local content of Table I' (h3, units i kappa^2 H^4 a^2 delta^4/16pi^2, B/C sign):"
          f" V5 {c[('I', 'V5')]}, V5b {c[('I', 'V5b')]}")
    print(f"regulated totals incl. the 4-point term {CI.LOCAL_4PT_D3}: A + 4pt = {tot[('I', 'V5')] + CI.LOCAL_4PT_D3},"
          f" kinetic 0, cross {tot[('III', 'R3')]};  sum = {tot[('I', 'V5')] + CI.LOCAL_4PT_D3 + tot[('III', 'R3')]}")
    print("renormalized (c_j = -d_j + Delta c_j, vertices added): the d3 cancel; the constant source is")
    print(f"   (4pi)^2 Delta c3 + 2 + h3 + c_kin + c_cross, e.g. with T28's pairing (V5, rep R, canonical): "
          f"(4pi)^2 Delta c3 + {CI.LOCAL_4PT_D3 + c[('I', 'V5')] + c[('II', 'R')] + c[('III', 'canonical')]}")
    print("ALL PAIRING CHECKS PASSED" if (ok_kin and ok_x and ok_A) else "PAIRING CHECK FAILED")
