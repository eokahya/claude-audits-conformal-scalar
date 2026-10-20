"""check_finite_prescriptions.py -- can any treatment of the D=4 A propagator reproduce the printed
finite 1/y parts of the kinetic Totals (Paper B Tables XI-XX)?  (diagnostic for T17)

Purpose
    At D=4 the B and C propagators equal F exactly (the sums of (47), (48) vanish term by term), so any
    ambiguity in a 'finite D=4 1/y part' can only come from the treatment of A.  Write
        A4 = 4/y + lam*ln(y) + kap'        (units N = H^2/(16 pi^2); (46) gives lam=-2, kap'=-1+2 ln 4)
    and compute the 1/y coefficient (dropping ln y / y) of every f_X at D=4 as a function of (lam, kap'),
    with the rows as printed and C_A=3, C_C=4 at D=4, for s_C = -1 and +1.  Then ask whether some
    (lam, kap') reproduces all printed finite parts.
Expected result: no solution (the zeta entry does not depend on lam, kap' at all; alpha and beta2
    force lam = kap' = 0, which contradicts gamma1-gamma3).
Runtime: about 1 min.
"""
import sympy as sp
import printed_inputs as pi_
from printed_targets import PRINTED
from check_D4_direct import ev
from engine import y, D

lam, kap = sp.symbols("lam kap")
A4 = 4 / y + lam * sp.log(y) + kap
F4 = sp.Integer(4) / y
rs = pi_.rows()
for sC in (-1, +1):
    eqs = []
    print("=== s_C = %+d ===" % sC)
    for op in pi_.OPERATORS:
        tot = 0
        for comp, Xe, c in [("A", A4, 3), ("B", F4, 1), ("C", F4, 4 * sC)]:
            e = rs[op][comp]
            if e == 0:
                continue
            e = e.subs({pi_.CAi: sp.Rational(1, 3)}).subs(D, 4)
            Xu = A4 if (comp == "C" and rs[op]["C_uses_A"]) else Xe
            tot += c * ev(e, Xu, F4)
        L = sp.Symbol("L")
        g = sp.expand(sp.expand(sp.expand_log(tot, force=True)).subs(sp.log(y), L))
        c1 = sp.expand(g.coeff(y, -1).coeff(L, 0) / 256)
        cl = sp.expand(g.coeff(y, -1).coeff(L, 1) / 256)
        print("  %-6s 1/y: %-28s ln(y)/y: %-10s printed 1/y: %s" % (op, c1, cl, PRINTED[op]["fin"]))
        eqs.append(c1 - PRINTED[op]["fin"])
    sol = sp.solve(eqs, [lam, kap], dict=True)
    print("  common solution (lam, kap') reproducing all printed 1/y parts:", sol if sol else "none")
