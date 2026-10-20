"""check_variants.py -- diagnosis of the printed discrepancies; weights; (E1) variants; relation to (56).

Purpose
    After the derivation (check_rows.py), find which simple input variants reproduce the printed
    entries that disagree, and test the normalization conventions:
      (1) Table VIII row 7: the printed Total is the sum of the rows with the DERIVED ln a coefficient.
      (2) Table IX row 7 and Table X row 7: systematic search over N' (power of Box/H^2), alpha' and
          beta' (sign / factor-2 slips) for variants that reproduce the printed entry.
      (3) Table X row 8 and Total: alpha = -256 instead of -252 reproduces the printed constant and,
          together with (2), the printed Total exactly.
      (4) Table IX Total: the printed constant 51/2 versus the printed rows (27/2); single-entry
          changes that would reproduce it.
      (5) Weights: printed/raw ratios (VIII: 1/144 included; X: 1/12 not included).
      (6) (E1) with Dop^2 (as the printed second line) and with Dop^3 (the operator Box^3/H^2).
      (7) Pre-Erratum Table III row 1 (2 ln x/x, still shown in Table X): row result still 0.
      (8) Information for T32: the (56)-form coefficients implied by the totals through (28), (31),
          for the printed and the derived totals and several weight choices.
Expected result: see expected_output/check_variants.txt.
Runtime: about 3 s.
"""
import itertools
import sympy as sp
import derived as DV
import printed_targets as PT
import printed_inputs as PI

R = sp.Rational
La, a = DV.La, DV.a


def cf(N, al, be, w=1):
    """closed formula for a (aa')^2(a^2+a'^2) row"""
    return (sp.nsimplify(-w*2**N*al), sp.nsimplify(w*2**N*((3 + R(N, 2))*al - be)))


print("(1) Table VIII row 7: replace the printed ln a coefficient -101/24 by the derived -1/2")
s0 = sum(PT.PRINTED['VIII'][n][0] for n in range(1, 9)) - PT.PRINTED['VIII'][7][0] + R(-1, 2)
s1 = sum(PT.PRINTED['VIII'][n][1] for n in range(1, 9))
print(f"    sum of rows = a[{s0} ln a + {s1}]   printed Total = a{PT.PRINTED['VIII']['Total']}  ->",
      "reproduced" if (s0, s1) == PT.PRINTED['VIII']['Total'] else "not reproduced")

print("(2) search for variants reproducing the printed row-7 entries (closed formula)")
for T, tab, w in (('IX', 'II', 1), ('X', 'III', 1), ('VIII', 'I', R(1, 144))):
    n, lab, E, N, coef = PI.ROWS[tab][6]
    al, be = coef.get('lnx/x', 0), coef.get('1/x', 0)
    target = PT.PRINTED[T][7]
    hits = []
    for Np, fa, fb in itertools.product(range(0, 4), (1, -1, 2, R(1, 2)), (1, -1, 2, R(1, 2), 0)):
        if cf(Np, fa*al, fb*be, w) == target:
            hits.append((Np, fa, fb))
    print(f"    Table {T} row 7 printed a{target}; derived (N={N}) a{cf(N, al, be, w)}")
    print(f"       variants (N', alpha'/alpha, beta'/beta) reproducing the print: {hits if hits else 'none'}")

print("(3) Table X row 8 and Total")
n, lab, E, N, coef = PI.ROWS['III'][7]
for alp in (-252, -256):
    print(f"    alpha = {alp}, beta = -66, N = 0: a{cf(0, alp, -66)}")
print(f"    printed row 8: a{PT.PRINTED['X'][8]}")
rows_var = {5: cf(3, 1, 0), 6: cf(2, -28, 1), 7: cf(2, 178, -26), 8: cf(0, -256, -66)}
tot = (sum(v[0] for v in rows_var.values()), sum(v[1] for v in rows_var.values()))
print(f"    rows 5, 6 (as printed), row 7 with N'=2, row 8 with alpha=-256: Total a{tot}"
      f"  printed a{PT.PRINTED['X']['Total']} ->", "reproduced" if tot == PT.PRINTED['X']['Total'] else "no")

print("(4) Table IX Total: printed constant 51/2")
pr = PT.PRINTED['IX']
c_rows = sum(pr[n][1] for n in range(1, 9))
print(f"    sum of printed row constants = {c_rows}; printed Total constant = {pr['Total'][1]};"
      f" difference = {pr['Total'][1] - c_rows}")
for r in (5, 6, 7, 8):
    need = pr['Total'][1] - (c_rows - pr[r][1])
    print(f"    the printed Total would follow if row {r} had constant {need} (printed {pr[r][1]})")

print("(5) weights implicit in the printed entries (printed / raw)")
inp_raw = DV.default_inputs()
inp_raw['weight_in_entry'] = {'VIII': False, 'IX': False, 'X': False}
raw = DV.assemble(inp_raw)
for T in ('VIII', 'IX', 'X'):
    rat = []
    for n in (5, 6, 7, 8):
        r = raw['rows'][T][n]['lead']
        p = PT.PRINTED[T][n]
        rat.append(tuple(sp.nsimplify(p[i]/r[i]) for i in (0, 1)))
    print(f"    Table {T}: rows 5-8 ratios {rat}")
w = {t: sp.nsimplify(PI.WEIGHT[t].subs(PI.D, 4)) for t in PI.WEIGHT}
print(f"    Appendix-A weights at D = 4: kt^2/kappa^2 = {w['I']}, ktt^2/kappa^2 = {w['III']}")

print("(6) (E1): (1/a^2)(aa')^3 (Box^3/H^2)[ln x/(3x)] with Dop^3 and with Dop^2")
for nb in (3, 2):
    inp = DV.default_inputs()
    inp['e1_box_power'] = nb
    out = DV.assemble(inp)
    print(f"    Dop^{nb}: {sp.expand(out['E1'])}")
print(f"    printed (E1) final: {PT.E1_PRINTED['final']}")

print("(7) pre-Erratum Table III row 1 (2 ln x/x) as shown in Table X column 1")
inp = DV.default_inputs()
rowsIII = list(inp['rows']['III'])
n, lab, E, N, coef = rowsIII[0]
rowsIII[0] = (n, lab, E, N, dict(PI.ROW1_III_PRE_ERRATUM))
inp['rows']['III'] = rowsIII
inp['weight_in_entry'] = {'VIII': True, 'IX': True, 'X': False}
out = DV.assemble(inp)
print(f"    row 1 with 2 ln x/x: lead {out['rows']['X'][1]['lead']}, a^0 part {out['rows']['X'][1]['a0']}")

print("(8) information for T32: (56)-form coefficients from the totals through (28), (31)")
print("    natural reading: r.h.s. = u0 H^4/(4pi)^2 [A a ln a + B a]  =>  u = u0 {1 + (kappa^2 H^2/(64 pi^2)) [A a ln a + (B-A) a]}")
c56 = (R(3603, 2**9*15), R(50033, 2**10*15))
print(f"    printed (56) = Erratum (6): u = u0 {{1 - (kappa^2 H^2/pi^2) [ -{c56[0]} a ln a + {c56[1]} a ]}}")


def form56(A, B):
    """coefficients (c1, c2) of u = u0{1 - (kappa^2H^2/pi^2)[c1 a ln a + c2 a]} in the NATURAL reading"""
    return (sp.nsimplify(-A/64), sp.nsimplify(-(B - A)/64))


cases = {
    'printed totals, VIII + IX + X/12': (1, 1, R(1, 12), 'printed'),
    'printed totals, VIII + IX + X/144': (1, 1, R(1, 144), 'printed'),
    'printed totals, VIII + IX + X': (1, 1, 1, 'printed'),
    'derived totals (raw X), VIII + IX + X/12': (1, 1, R(1, 12), 'derived'),
}
der = DV.assemble(inp_raw)            # raw totals
der_k = DV.assemble()                 # kappa^2 totals
for lab, (w8, w9, w10, src) in cases.items():
    if src == 'printed':
        A = w8*PT.PRINTED['VIII']['Total'][0] + w9*PT.PRINTED['IX']['Total'][0] + w10*PT.PRINTED['X']['Total'][0]
        B = w8*PT.PRINTED['VIII']['Total'][1] + w9*PT.PRINTED['IX']['Total'][1] + w10*PT.PRINTED['X']['Total'][1]
    else:
        A = der_k['totals']['VIII'][0] + der['totals']['IX'][0] + w10*der['totals']['X'][0]
        B = der_k['totals']['VIII'][1] + der['totals']['IX'][1] + w10*der['totals']['X'][1]
    c1, c2 = form56(A, B)
    note = ''
    if (c1, c2) == (-c56[0], c56[1]):
        note = '  == printed (56) magnitudes, with the OPPOSITE overall sign'
    elif (c1, c2) == (c56[0], -c56[1]):
        note = '  == printed (56) with the opposite sign of both terms'
    elif (-c1, -c2) == (-c56[0], c56[1]):
        note = '  == printed (56) exactly'
    print(f"    {lab:44s}: A={sp.nsimplify(A)}, B={sp.nsimplify(B)} -> natural (c1, c2) = ({c1}, {c2}){note}")
print("    (c1, c2) printed: (-%s, %s)" % c56)
