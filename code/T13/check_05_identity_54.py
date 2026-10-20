"""check_05_identity_54.py -- the distributional identities (54), (55), (56) of Paper B.

Purpose
    Test-function check (general D) of the identities used to go from (53) to (57) in
    Paper B (arXiv:1704.05880v3), adapting part (C) of the prior KW07 audit script
    check_41_44.py to the rescaled frame (no a^{D-2} in the vertex).

Checks
    (a) (55) from its definition with g^ = a^2 eta (general D), and a^2 Box = d^mu d_mu - (D-2) H a d_0.
    (b) (54) first line: d_mu d^mu delta = (-d_0^2 + lap) delta (trivial; kernel form).
    (c) Derived identity (54b'):  d^mu(ln a d_mu delta) = (1/2) ln(aa') d^2 delta + (1/2) H^2 a^2 delta
        = [ (1/2) ln(aa') a^2 Box + (D-2)/2 ln(aa') H a d_0 + (1/2) H^2 a^2 ] delta,  general D;
        false with ln(a^2) in place of ln(aa'); lap counterpart ln a lap delta = (1/2) ln(aa') lap delta;
        d^mu d_mu ln a = -H^2 a^2 (the rescaled-frame analogue of KW07's Box ln a = -(D-1) H^2).
    (d) Printed (54) second line, -[H a d_0 + (1/2) ln(aa') a^2 Box + (D-2)/2 ln(aa') H a d_0
        - ln(aa') lap] delta: compared with the left-hand side; its equivalent compact form
        -H a d_0 delta + (1/2) ln(aa') (d_0^2 + lap) delta.
    (e) x <-> x' symmetry (formal self-adjointness w.r.t. d^Dx) of the left-hand side, of the
        derived right-hand side and of the printed right-hand side.

Method
    SymPy; kernels act on f(eta, x1) (lap -> d_1^2); a(eta) opaque with a' = H a^2;
    ln(aa') X delta acts as L X f + X(L f).

Expected result
    (a)-(c) True (ln(a^2) variant False); (d) printed identity False, compact form True;
    (e) LHS True, derived RHS True, printed RHS False.

Runtime
    < 1 s.
"""
import sympy as sp
import common as C

D, H, t, f, a, L = C.D, C.H, C.t, C.f, C.a_t, C.L_t
d0, lap, flat, a2Box, symln = C.d0, C.lap, C.flat_box, C.a2Box, C.sym_ln


def same(e1, e2):
    dif = C.coeffs(sp.expand(e1 - e2))
    return all(sp.simplify(v) == 0 for v in dif.values())


print("== (a) (55) from the definition with g^ = a^2 eta, general D ==")
box_def = (-d0(a**(D - 2)*d0(f)) + a**(D - 2)*lap(f))/a**D          # (1/sqrt(-g)) d_mu(sqrt(-g) g^{mu nu} d_nu f)
box55 = -d0(d0(f))/a**2 - (D - 2)*H/a*d0(f) + lap(f)/a**2
print("  definition == printed (55):", same(box_def, box55))
print("  a^2 Box == d^mu d_mu - (D-2) H a d_0  (rescaled-frame form):", same(a**2*box55, flat(f) - (D - 2)*H*a*d0(f)))

print("== (b) (54) first line ==")
print("  d_mu d^mu delta acting on f == (-d_0^2 + lap) f:", same(flat(f), -d0(d0(f)) + lap(f)))

print("== (c) derived identity for d^mu(ln a d_mu delta), general D ==")
lhs = -d0(L*d0(f)) + L*lap(f)                                       # d^mu(L d_mu f)
rhs = sp.Rational(1, 2)*symln(flat) + sp.Rational(1, 2)*H**2*a**2*f
rhs_pb = (sp.Rational(1, 2)*symln(a2Box) + (D - 2)/2*H*symln(lambda g: a*d0(g))
          + sp.Rational(1, 2)*H**2*a**2*f)
print("  d^mu(ln a d_mu delta) == (1/2) ln(aa') d^2 delta + (1/2) H^2 a^2 delta:", same(lhs, rhs))
print("  ... == [(1/2) ln(aa') a^2 Box + (D-2)/2 ln(aa') H a d_0 + (1/2) H^2 a^2] delta:", same(lhs, rhs_pb))
wrong = L*flat(f) + sp.Rational(1, 2)*H**2*a**2*f                    # ln(a^2)/2 = ln a in front
print("  ... with ln(a^2) instead of ln(aa'):", same(lhs, wrong))
print("  ln a lap delta == (1/2) ln(aa') lap delta:", same(L*lap(f), sp.Rational(1, 2)*symln(lap)))
print("  d^mu d_mu ln a == -H^2 a^2:", sp.simplify(C.ev(flat(L)) + H**2*a**2) == 0)

print("== (d) printed (54), second line ==")
pr54 = -(H*a*d0(f) + sp.Rational(1, 2)*symln(a2Box) + (D - 2)/2*H*symln(lambda g: a*d0(g)) - symln(lap))
print("  printed RHS == d^mu(ln a d_mu delta):", same(lhs, pr54))
compact = -H*a*d0(f) + sp.Rational(1, 2)*symln(lambda g: d0(d0(g)) + lap(g))
print("  printed RHS == -H a d_0 delta + (1/2) ln(aa')(d_0^2 + lap) delta:", same(pr54, compact))
dif = C.coeffs(sp.expand(pr54 - lhs))
print("  printed RHS - LHS acting on f: coefficients (A_ = a, L_ = ln a):",
      {kk: sp.factor(v) for kk, v in dif.items() if sp.simplify(v) != 0})

print("== (e) x <-> x' symmetry (formal self-adjointness) ==")
for name, e in (("LHS d^mu(ln a d_mu delta)", lhs), ("derived RHS", rhs), ("printed RHS of (54)", pr54)):
    ok, dd = C.is_symmetric(sp.expand(e))
    print(f"  {name:28s}: {ok}" + ("" if ok else f"   (O - O^T: { {k_: v for k_, v in dd.items() if v != 0} })"))
