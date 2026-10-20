"""
check_04_renormalization.py  --  T28: counterterm vertices, C (40)-(42) and the renormalized local part (43) = (11)

Purpose
    (1) Second variations of the counterterm Lagrangian C (10), in D dimensions, compared with the vertex
        rules B (132)-(136) that C (40)-(43) rely on (C prints no vertex rules).
    (2) Renormalized local structure: add the vertices with c_i of C (40)-(41), use (42), take D = 4.
    (3) (42) d5 = 2(D-2) d1 for the derived (closed-form) d_i, for the printed C (35), (39) and for B (166), (170).

Method
    Exact SymPy.  Conformal coordinates, a = -1/(H eta), one spatial coordinate x standing for the
    D-1 spatial ones (the operators are linear with constant spatial coefficients; D enters through the
    term -(D-2) a H d_0 of the D-dimensional de Sitter d'Alembertian  Box = a^-2 (-d0^2 - (D-2) a H d0 + Lap)).
    The vertex of a quadratic action S = 1/2 int phi O phi is the flat-measure symmetric kernel; for
    int a^2 (Box phi)^2 it is Box^T a^2 Box with Box^T the flat-measure transpose,
    Box^T f = -d0^2 (a^-2 f) + (D-2) H d0 (a^-1 f) + a^-2 Lap f;  the transpose property is verified with
    an explicit boundary current.

Expected result
    c1, c3, c4 vertices = B (132), (134), (136).  c2: the flat contraction -1/2 c2 kappa^2 H^2 d phi.d phi of C (10)
    gives i c2 kappa^2 H^2 d^2 delta = i c2 kappa^2 H^2 [a^2 Box + (D-2) H a d0] delta, not B (133)'s a^2 Box.
    With B (132)-(136), vertices ADDED, c_i from (40)-(41) and (42): local part of -iM^2_ren =
    i kappa^2 a^2 [Dc1 Box^2 + (Dc2 + (D-2) Dc1) H^2 Box + Dc3 H^4 + Dc4 H^2 Lap/a^2 + 2(D-2) Dc1 (H/a) d0 Box] delta^D,
    i.e. at D = 4 the printed (43) with Dc2 -> Dc2 + 2 Dc1.  Subtracting the vertices does not cancel the poles.
    (42) holds exactly in D for the closed forms, to O(D-4) for C's printed expansions.

Runtime  ~ 10 s.
"""
import sympy as sp
import printed_inputs as P
from derived import laurent, default_inputs, assemble

eta, x, H, D = sp.symbols('eta x H D')
a = -1 / (H * eta)
f = sp.Function('f')(eta, x)
g = sp.Function('g')(eta, x)
h = sp.Function('h')(eta, x)


def Box(u):
    return a**-2 * (-sp.diff(u, eta, 2) - (D - 2) * a * H * sp.diff(u, eta) + sp.diff(u, x, 2))


def BoxT(u):
    return -sp.diff(a**-2 * u, eta, 2) + (D - 2) * H * sp.diff(a**-1 * u, eta) + a**-2 * sp.diff(u, x, 2)


def zero(e):
    return sp.simplify(sp.expand(e)) == 0


print('--- (0) background identities ---')
print('  d_eta a = H a^2 :', zero(sp.diff(a, eta) - H * a**2))
flat = -sp.diff(g, eta, 2) + sp.diff(g, x, 2)
print('  d^2 g = a^2 Box g + (D-2) H a d0 g :', zero(flat - a**2 * Box(g) - (D - 2) * H * a * sp.diff(g, eta)))
J0 = -f * sp.diff(a**-2 * h, eta) + sp.diff(f, eta) * a**-2 * h + (D - 2) * H * f * a**-1 * h
J1 = a**-2 * (f * sp.diff(h, x) - sp.diff(f, x) * h)
print('  f Box^T h - (Box f) h = d0 J0 + dx J1 (transpose property):',
      zero(f * BoxT(h) - Box(f) * h - sp.diff(J0, eta) - sp.diff(J1, x)))

print('--- (1) vertices of C (10) (coefficient of i kappa^2 delta^D, operator acting on delta) ---')
V1 = BoxT(a**2 * Box(g))
B132 = a**2 * Box(Box(g)) + (D - 2) * H**2 * a**2 * Box(g) + 2 * (D - 2) * H * a * sp.diff(Box(g), eta)
print('  c1:  Box^T a^2 Box  -  [a^2 Box^2 + (D-2) H^2 a^2 Box + 2(D-2) H a d0 Box]  = 0 :', zero(V1 - B132))
V2flat = H**2 * flat
B133 = H**2 * a**2 * Box(g)
print('  c2:  flat contraction gives H^2 d^2;  H^2 d^2 - B(133) H^2 a^2 Box =', sp.simplify(V2flat - B133))
print('  c3:  1/2 c3 kappa^2 H^4 a^2 phi^2 -> c3 H^4 a^2 (= B (134))')
print('  c4:  -1/2 c4 kappa^2 H^2 (grad phi)^2 -> c4 H^2 Lap (= B (136))')

print('--- (2) renormalized local structure with B (132)-(136) ---')
r = assemble(default_inputs('closed'))
for k, v in r['ren_local_D'].items():
    print('  %-16s general D: %-32s  D=4: %-22s printed (43): %s' % (k, sp.factor(v), r['ren_local_D4'][k],
                                                                    P.TARGETS_C_ren_local[k]))
inp = default_inputs('closed')
inp['counterterm_sign'] = -1
rs = assemble(inp)
print('  vertices SUBTRACTED instead (c_i as in (40)-(41)):')
for k, v in rs['ren_local_D'].items():
    print('    %-16s %s' % (k, sp.factor(v)))

print('--- (2b) literal C (10) c2 vertex (flat d^2): extra term i kappa^2 a^2 (D-2) c2 (H^3/a) d0 delta^D ---')
dC = P.TARGETS_C_d
c2_div = -(dC[2]) + (P.D - 2) * dC[1]          # c2 - Delta c2 with the printed C d1, d2
print('  Laurent of (D-2)(-d2 + (D-2) d1), printed C d_i:', laurent((P.D - 2) * c2_div))
dV = r['d_expr']
print('  same with derived (closed-form) d_i:            ', laurent((P.D - 2) * (-dV[2] + (P.D - 2) * dV[1])))

print('--- (3) relation (42) d5 = 2(D-2) d1 ---')
for variant in ('closed', 'expansions'):
    rr = assemble(default_inputs(variant))
    ex = sp.simplify(rr['d_expr'][5] - 2 * (P.D - 2) * rr['d_expr'][1])
    print('  derived (%s): d5 - 2(D-2) d1 = %s ; Laurent %s' % (variant, ex, rr['rel42']))
print('  printed C (35),(39): Laurent of d5 - 2(D-2) d1 =', laurent(dC[5] - 2 * (P.D - 2) * dC[1]),
      '; exact difference =', sp.factor(sp.simplify(dC[5] - 2 * (P.D - 2) * dC[1])))
print('  printed B (166),(170) closed forms: d5 - 2(D-2) d1 =',
      sp.simplify(P.B_T[5]['first'] - 2 * (P.D - 2) * P.B_T[1]['first']))
