"""check_03_contractions.py -- Paper B (52): the four coincident graviton contractions.

Purpose
    Explicit-component check (independent of the symbolic tensor algebra used in
    derived.py) of the four contractions of the coincident graviton propagator that
    enter (17) of Paper B (arXiv:1704.05880v3), built from the printed tensor factors
    (42)-(44) and the coincident scalar propagators Lambda = i Delta_A(x;x), b, c.

Checks
    (a) For D = 4, 5, 6, 7: explicit arrays T^A, T^B, T^C (D^4 components, from (42)-(44));
        i[^a_a D^r_r], i[^ab D_ab], i[^a_a D^{rs}], i[_{ar} D^{rs}] component by component
        == the exact-D closed forms of derived.contractions (symbolic Lambda, b, c).
    (b) Pair-exchange and within-pair symmetry of X_{ab rs}; trace identities
        tr i[_{ar} D^{rs}] = i[^ab D_ab] and eta_{rs} i[^a_a D^{rs}] = i[^a_a D^r_r].
    (c) D = 4 finite parts (b -> -h, c -> +h, h = H^2/16 pi^2) compared with the printed (52),
        including the tensor structures (etabar versus eta) of the third and fourth lines.

Method
    SymPy, explicit components.

Expected result
    (a), (b) True for all D; (c) lines 1, 2, 4 agree with the print; line 3: the A part
    carries etabar^{rs} (printed without a tensor) and the finite part is
    [2 d^r_0 d^s_0 + 2 etabar^{rs}] h (printed: coefficient 1 of etabar^{rs}).

Runtime
    about 2 s.
"""
import itertools
import sympy as sp
import common as C
import derived as DV
from printed_inputs import INPUTS
from printed_targets import TARGETS

Lam, b, c, h = sp.symbols('Lambda b c h')
print("== (a), (b) explicit components vs exact-D closed forms ==")
for Dn in (4, 5, 6, 7):
    eta, u, eb, TA, TB, TC = C.components(Dn, INPUTS['tA'][0:1] + (INPUTS['tA'][1].subs(C.D, Dn),),
                                          INPUTS['tB'], (INPUTS['tC'][0].subs(C.D, Dn), INPUTS['tC'][1].subs(C.D, Dn)))
    ei = eta.inv()
    Rg = range(Dn)
    Xc = {}
    for m, n, r, s in itertools.product(Rg, repeat=4):
        Xc[(m, n, r, s)] = TA(m, n, r, s)*Lam + TB(m, n, r, s)*b + TC(m, n, r, s)*c
    sym_ok = all(sp.simplify(Xc[(m, n, r, s)] - Xc[(r, s, m, n)]) == 0 and
                 sp.simplify(Xc[(m, n, r, s)] - Xc[(n, m, r, s)]) == 0 for m, n, r, s in itertools.product(Rg, repeat=4))
    X1 = sp.expand(sum(ei[m, n]*ei[r, s]*Xc[(m, n, r, s)] for m, n, r, s in itertools.product(Rg, repeat=4)))
    X2 = sp.expand(sum(ei[m, r]*ei[n, s]*Xc[(m, n, r, s)] for m, n, r, s in itertools.product(Rg, repeat=4)))
    X3 = sp.Matrix(Dn, Dn, lambda r, s: sp.expand(sum(ei[m, n]*ei[r, p]*ei[s, q]*Xc[(m, n, p, q)]
                                                      for m, n, p, q in itertools.product(Rg, repeat=4))))
    X4 = sp.Matrix(Dn, Dn, lambda a_, s: sp.expand(sum(ei[r, l]*ei[s, kk]*Xc[(a_, r, l, kk)]
                                                       for r, l, kk in itertools.product(Rg, repeat=3))))
    con = DV.contractions(dict(INPUTS), Lam, b, c)
    sub = {C.D: Dn}
    ok1 = sp.simplify(X1 - con['X1'].subs(sub)) == 0
    ok2 = sp.simplify(X2 - con['X2'].subs(sub)) == 0
    # closed forms: X3^{rs} = ce etabar^{rs} + cu d^r_0 d^s_0 ; X4_a^s = ce deltabar^s_a + cu d^0_a d^s_0
    ce3, cu3 = (v.subs(sub) for v in con['X3'])
    ce4, cu4 = (v.subs(sub) for v in con['X4'])
    ebup = [[ei[i, j] + (1 if i == j == 0 else 0) for j in Rg] for i in Rg]      # etabar^{rs}
    dbar = [[(1 if i == j else 0) - (1 if i == j == 0 else 0) for j in Rg] for i in Rg]  # deltabar^s_a
    d00 = [[1 if i == j == 0 else 0 for j in Rg] for i in Rg]
    ok3 = all(sp.simplify(X3[r, s] - (ce3*ebup[r][s] + cu3*d00[r][s])) == 0 for r in Rg for s in Rg)
    ok4 = all(sp.simplify(X4[a_, s] - (ce4*dbar[a_][s] + cu4*d00[a_][s])) == 0 for a_ in Rg for s in Rg)
    tr4 = sp.simplify(sum(X4[a_, a_] for a_ in Rg) - X2) == 0
    tr3 = sp.simplify(sum(eta[r, s]*X3[r, s] for r in Rg for s in Rg) - X1) == 0
    print(f"  D={Dn}: symmetries {sym_ok}; X1 {ok1}; X2 {ok2}; X3 {ok3}; X4 {ok4}; "
          f"tr X4 = X2 {tr4}; eta.X3 = X1 {tr3}")

print("== (c) D = 4 finite parts (b -> -h, c -> +h) versus the printed (52) ==")
con4 = DV.contractions(dict(INPUTS), Lam, b, c)
fin = lambda e: sp.simplify(e.subs(Lam, 0).subs({b: -h, c: h}).subs(C.D, 4))
Acoef = lambda e: sp.factor(sp.expand(e).coeff(Lam))
P = TARGETS['eq52']
rows = [
    ("X1 = i[^a_a D^r_r]", Acoef(con4['X1']), P['X1']['A'], fin(con4['X1']), P['X1']['fin']),
    ("X2 = i[^ab D_ab]", Acoef(con4['X2']), P['X2']['A'], fin(con4['X2']), P['X2']['fin']),
    ("X3 etabar^{rs} part", Acoef(con4['X3'][0]), "%s (no tensor printed)" % P['X3']['A'],
     fin(con4['X3'][0]), P['X3']['fin_etabar']),
    ("X3 d^r_0 d^s_0 part", Acoef(con4['X3'][1]), 0, fin(con4['X3'][1]), P['X3']['fin_d0d0']),
    ("X4 deltabar^s_a part", Acoef(con4['X4'][0]), P['X4']['A'], fin(con4['X4'][0]), P['X4']['fin_deltabar']),
    ("X4 d^0_a d^s_0 part", Acoef(con4['X4'][1]), 0, fin(con4['X4'][1]), P['X4']['fin_d0d0']),
]
for name, Ad, Ap, Fd, Fp in rows:
    okA = (sp.simplify(Ad - Ap) == 0) if not isinstance(Ap, str) else 'see note'
    okF = sp.simplify(Fd - Fp) == 0
    print(f"  {name:22s} A: derived {Ad}  printed {Ap}  [{okA}] ; finite D=4: derived {Fd}  printed {Fp}  [{okF}]")
print("  note: the printed third line has no tensor on its A part; read as etabar^{rs} it agrees, read as a scalar")
print("        (or as eta^{rs}) it does not.  The printed fourth line has i[_{ab} D^{rs}] for i[_{ar} D^{rs}].")
