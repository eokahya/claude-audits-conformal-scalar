"""check_07_symmetry.py -- x <-> x' symmetry of the 4-point kernels (an internal consistency test).

Purpose
    -iM^2_4pt(x;x') is a second functional derivative (Paper B (13)), so it must be symmetric
    under x <-> x'.  For a local kernel O_x delta^D(x-x') this means that the differential
    operator O is formally self-adjoint with respect to d^Dx (flat measure, rescaled frame).
    The test is applied order by order in eps = D - 4 (pole part and finite part separately)
    to the derived kernel and to the printed (53), (54) and (57) of Paper B
    (arXiv:1704.05880v3).  It needs no derivation of the coefficients: it tests the printed
    expressions against themselves.

Checks
    pole and finite parts of: derived (57'); printed (53); printed (57); the printed
    (54) right-hand side; also the single structures H a d_0 delta, a^2 Box delta,
    a^{D/2} Box delta, ln(aa') d^2 delta, H^2 a^2 delta.

Method
    SymPy; operator O = c_tt(eta) d_0^2 + c_xx(eta) lap + c_t(eta) d_0 + c_0(eta), adjoint
    O^T g = d_0^2(c_tt g) + c_xx lap g - d_0(c_t g) + c_0 g; symmetric iff O = O^T.

Expected result
    derived: True / True; printed (53): True / True; printed (57): False / False;
    printed (54) RHS: False; H a d_0: False; a^2 Box: False; ln(aa') d^2, H^2 a^2: True.

Runtime
    about 2 s.
"""
import sympy as sp
import common as C
from printed_inputs import INPUTS

D, H, t, f, a, L, Pc = C.D, C.H, C.t, C.f, C.a_t, C.L_t, C.Pc
d0, lap, flat, a2Box, symln = C.d0, C.lap, C.flat_box, C.a2Box, C.sym_ln
R = sp.Rational

der57 = (D*(D - 1)/4*(Pc*flat(f) - symln(flat)) - D*(Pc*lap(f) - symln(lap)) - D*(D - 1)/4*H**2*a**2*f
         + (D - 4)/(2*(D - 2)*(D - 3))*(D*d0(d0(f)) + (D - 2)*lap(f)))
aD2Box = lambda g: a**(D/2 - 2)*a2Box(g)
aD21d0 = lambda g: H*a**(D/2 - 1)*d0(g)
pr57 = (Pc*D*(D - 5)/4*aD2Box(f) - R(1, 4)*symln(aD2Box) + (Pc*(D - 2) - R(1, 2))*aD21d0(f)
        - R(1, 2)*symln(aD21d0) - Pc*D*(D - 5)/4*lap(f) - R(1, 2)*symln(lap))
r = sp.simplify(H**2/(4*sp.pi**(D/2))/INPUTS['k'])
dmuL = lambda g: -d0(L*d0(g)) + L*lap(g)
pr53 = Pc*(D*(D - 1)/4 - D)*flat(f) - r*((D*(D - 1)/4 - D)*dmuL(f) + R(1, 4)*d0(d0(f)))

print("== symmetry of the Laurent coefficients (pole part, finite part) ==")
for name, K in (("derived (57')", der57), ("printed (53)", pr53), ("printed (57)", pr57)):
    lc = C.laurent_op(K)
    Pop = C.op_from({kk: v[0] for kk, v in lc.items()})
    Fop = C.op_from({kk: v[1] for kk, v in lc.items()})
    sp_, dp = C.is_symmetric(sp.expand(Pop))
    sf_, df = C.is_symmetric(sp.expand(Fop))
    print(f"  {name:15s}: pole part symmetric {sp_};  finite part symmetric {sf_}")
    if not sp_:
        print("       O^T - O (pole):", {kk: v for kk, v in dp.items() if v != 0})
    if not sf_:
        print("       O^T - O (finite):", {kk: v for kk, v in df.items() if v != 0})

print("== symmetry of single structures (exact D) ==")
pr54 = -(H*a*d0(f) + R(1, 2)*symln(a2Box) + (D - 2)/2*H*symln(lambda g: a*d0(g)) - symln(lap))
items = [("printed (54) RHS", pr54), ("H a d_0 delta", H*a*d0(f)), ("a^2 Box delta", a2Box(f)),
         ("a^{D/2} Box delta", aD2Box(f)), ("d^mu d_mu delta", flat(f)), ("ln(aa') d^2 delta", symln(flat)),
         ("ln(aa') lap delta", symln(lap)), ("H^2 a^2 delta", H**2*a**2*f),
         ("a^2 Box + (D-2) H a d_0", a2Box(f) + (D - 2)*H*a*d0(f)),
         ("ln a * d^2 delta (unsymmetrised)", L*flat(f))]
for name, K in items:
    ok, dd = C.is_symmetric(sp.expand(K))
    print(f"  {name:34s}: {ok}")
