"""compare_targets.py -- T14: derived targets (derived.assemble) versus the printed targets (printed_targets).

Purpose
    Produce the comparison table of the T14 chapter: A (30); B (22), (62), (63), (64)-(67).

Method
    * (22), (62), (63): exact comparison of coefficients (general D).
    * (64)-(67): both sides are written in the basis
          {H^2 a^2 Box, H^3 a d_0, H^4 a^2, H^2 lap}  and  ln a x {H^2 a^2 Box, H^3 a d_0, H^4 a^2}
      times -i kappa^2 k' delta^D, after a Laurent expansion in eps = D - 4 with
      Pc = pi cot(pi D/2) = 2/eps - pi^2 eps/6 + O(eps^3).  The printed powers a^{D/2}, a^{D/2-1} are expanded
      as a^2 (1 + (eps/2) ln a + ...), a (1 + (eps/2) ln a + ...) ("literal" reading); the "notation" reading
      replaces them by a^2, a.  Pole and finite parts of printed minus derived are listed.

Expected result
    (22), (62), (63) agree; (62) is minus KW07's printed (I.47)-(I.49) pattern.
    (64): extra pole -12/eps and finite part in H^4 a^2; literal a^{D/2} adds finite ln a terms (3, 6, -6).
    (65): agrees.  (66): agrees except the extra finite H^4 a^2 term (-4 in these units) and the H^2 typo.
    (67): differences = those of (64) + (66).
    Literal a^{D/2} in (67), converted to the units of (152): ln(aa') coefficients {-3, -6, +6}.

Runtime
    about 5 s.
"""
import sympy as sp
from printed_inputs import D, Pc
from derived import assemble, NINE_ORDER
import printed_targets as PT

eps = sp.Symbol('eps')
lna = sp.Symbol('lna')
r = assemble()


def laurent0(x):
    """pole + finite part in eps of an expression in D, Pc, lna."""
    ex = sp.sympify(x).subs(Pc, 2/eps - sp.pi**2*eps/6).subs(D, 4 + eps)
    return sp.expand(sp.series(sp.simplify(ex), eps, 0, 1).removeO())


OPS = ['H2 Box', 'H3 d0', 'H4', 'H2 lap']
P0 = {'H2 Box': 2, 'H3 d0': 1, 'H4': 2, 'H2 lap': 0}      # natural power of a in each basis operator


def to_basis_printed(dct, literal=True):
    """printed dict {(op, power): coeff} -> {op: laurent, ('ln', op): laurent}"""
    out = {}
    for (op, pw), co in dct.items():
        shift = sp.simplify(pw - P0[op])                  # e.g. D/2 - 2 = eps/2
        fac = sp.exp(shift*lna) if literal else 1
        ser = laurent0(co*fac)
        out[op] = out.get(op, 0) + ser.coeff(lna, 0)
        out[('ln', op)] = out.get(('ln', op), 0) + ser.coeff(lna, 1)
    return out


def to_basis_derived(dct):
    out = {}
    for op in OPS:
        out[op] = laurent0(dct.get(op, 0))
        out[('ln', op)] = sp.Integer(0)
    return out


def split(x):
    x = sp.expand(x)
    return sp.simplify(x.coeff(eps, -1)), sp.simplify(x.coeff(eps, 0))


print("== (22) and A (30) ==")
pr22 = [row[0] for row in PT.TERMS_22]
print("  derived", r['B22'], " printed", pr22, " agree:", r['B22'] == pr22)
print("  A (30): the four products <iS_c iS_c'>, <iS_c iS_d'>, <iS_d iS_c'>, <iS_d iS_d'> = (22) line 1:",
      "complete (all (I,J) pairs, checked in check_01 (c))")
print("== (62), (63) ==")
pr62 = [row[1] for row in PT.NINE_TERMS_62]
ok62 = all(sp.simplify(x - y) == 0 for x, y in zip(r['B62_ordered'], pr62))
print("  nine coefficients agree with the printed (62):", ok62)
for (nm, lab), x, row in zip(NINE_ORDER, r['B62_ordered'], PT.NINE_TERMS_62):
    print(f"     {row[0]:38s} derived {str(sp.factor(x)):22s} printed {sp.factor(row[1])}")
print("  crossed spatial pair (vanishes by homogeneity):", r['B62_cross']['dA'])
print("  printed (62) == -(KW07 printed (I.47)-(I.49) pattern):  KW07 printed = -derived, so (62) has the",
      "definition sign (S1 not inherited)")
print("  (63): C_A", sp.simplify(r['B63']['C_A'] - PT.CA_63) == 0, ", C_C", sp.simplify(r['B63']['C_C'] - PT.CC_63) == 0)

print("== (64)-(67): Laurent comparison, units -i kappa^2 k' delta^D; printed - derived = (pole/eps, finite) ==")
rows = []
for tag, prd, der in (('(64)', PT.P64, r['B64']), ('(65)', PT.P65, r['B65']), ('(66)', PT.P66, r['B66']),
                      ('(67)', PT.P67, r['B67'])):
    dB = to_basis_derived(der)
    for lit in (True, False):
        pB = to_basis_printed(prd, literal=lit)
        label = 'literal a^{D/2}' if lit else 'a^{D/2}->a^2'
        diffs = {}
        for kx in dB:
            pv = pB.get(kx, 0)
            if tag in ('(65)', '(66)'):          # printed at D = 4 only: compare finite parts
                dv = dB[kx].subs(eps, 0) if not dB[kx].has(eps) else sp.expand(dB[kx]).coeff(eps, 0)
                diffs[kx] = (0, sp.simplify(sp.expand(pv).coeff(eps, 0) - dv))
            else:
                diffs[kx] = split(pv - dB[kx])
        nonzero = {str(kx): v for kx, v in diffs.items() if v != (0, 0)}
        print(f"  {tag} [{label:16s}] derived (pole,fin):",
              {op: split(dB[op]) for op in OPS})
        print(f"  {tag} [{label:16s}] printed - derived :", nonzero if nonzero else 'none')
        rows.append((tag, label, nonzero))
print("== summary ==")
for tag, label, nz in rows:
    print(f"  {tag} {label:16s}: {'agree' if not nz else 'differ in ' + ', '.join(nz)}")

print("== literal a^{D/2} in (67): finite ln terms in the units of (152), i kappa^2/(4pi)^2 a^2 (...) ln(aa') ==")
# -i k^2 k' X ln a  with k'(4) = 2/(4pi)^2 and ln a = ln(aa')/2  ->  i k^2/(4pi)^2 (-X) ln(aa')
lit = to_basis_printed(PT.P67, literal=True)
conv = {op: sp.simplify(-sp.expand(lit[('ln', op)]).coeff(eps, 0)) for op in ('H2 Box', 'H3 d0', 'H4')}
print("  coefficients of ln(aa') H^2 Box, ln(aa') H^3 d0/a, ln(aa') H^4 :", conv)
