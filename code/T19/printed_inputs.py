"""printed_inputs.py -- printed inputs and printed targets of task T19, as sympy objects.

Paper B = Boran, Kahya, Park, arXiv:1704.05880v3 (pp. 6, 8, 11-15, read from 200 dpi page renders).
Task T19: the k ln(aa') part of i Delta_A in the 2nd, 5th and 6th terms of (B.104):
targets (B.109)-(B.112) and Table II.

INPUTS          equations the derivation is allowed to use (each with its source).
PRINTED_TARGETS printed values the derivation is compared with.  They are NEVER used as
                inputs; they are stored here only so that compare() in derived.py and the
                check scripts can read them.

Basis symbols (all at D = 4; each symbol stands for the full operator expression, the
operator acting on the function to its right; F = F(y) of (B.58)):
    G1   = (aa')^3 H^4 F                   G1y  = (aa')^3 H^4 y F'
    G2   = (aa')^2 (a^2+a'^2) H^4 F        G2y  = (aa')^2 (a^2+a'^2) H^4 y F'
    E1   = (aa')^2 H^2 Lap F               E1I  = (aa')^2 H^2 Lap I[F]
    E2   = (aa')(a^2+a'^2) H^2 Lap F       Z2   = (aa') Lap^2 I^2[F]
    T5b  = (aa')^2 H^3 a d_0 F   (printed (110))     T5bc = (aa')^2 H^3 a' d_0 F   (corrected)
    T5c  = (aa') H^2 a^2 F       (printed (110))     T5cc = (aa') H^2 a'^2 d_0^2 F (corrected)
    T6b  = (aa')^2 H^3 a' d'_0 F (printed (111))     T6bc = (aa')^2 H^3 a d'_0 F   (corrected)
    T6c  = (aa') H^2 a'^2 F      (printed (111))     T6cc = (aa') H^2 a^2 d'_0^2 F (corrected)
Nonlocal expressions are in units of kappa~^2 k with k -> H^2/(8 pi^2) at D = 4
(so the printed prefactor H^2/(8 pi^2) is 1 and 3H^2/(2 pi^2) is 12).
Local expressions are in units of i kappa~^2 k; LH2a2 = H^2 a^2 delta^D(x-x').

Run `python3 printed_inputs.py` to print everything.
"""
import sympy as sp

D, H = sp.symbols('D H', positive=True)
y, x = sp.symbols('y x', positive=True)
kt = sp.Symbol('kappa_t', positive=True)   # kappa~ of (B.19)

BASIS = sp.symbols('G1 G1y G2 G2y E1 E1I E2 Z2 T5b T5bc T5c T5cc T6b T6bc T6c T6cc')
(G1, G1y, G2, G2y, E1, E1I, E2, Z2, T5b, T5bc, T5c, T5cc, T6b, T6bc, T6c, T6cc) = BASIS
LH2a2 = sp.Symbol('LH2a2')

INPUTS = {
    'k45': dict(src='B (45), p. 6', expr=H**(D - 2) / (4 * sp.pi)**(D / 2) * sp.gamma(D - 1) / sp.gamma(D / 2),
                note="i Delta_A = A(y) + k ln(aa'); only the k ln(aa') part is used here"),
    'F58': dict(src='B (58), p. 8',
                expr=H**(D - 2) / (4 * sp.pi)**(D / 2) * sp.gamma(D / 2 - 1) * (4 / y)**(D / 2 - 1),
                note="i Delta_cf = Gamma(D/2-1)/(4 pi)^(D/2) (4/Dx^2)^(D/2-1) = (aa')^(D/2-1) F(y): "
                     "a FLAT function of x - x'"),
    'F_norm': dict(src='B (58)', expr=H**(D - 2) / (4 * sp.pi)**(D / 2) * sp.gamma(D / 2 - 1) * 4**(D / 2 - 1)),
    'F_power': dict(src='B (58)', expr=1 - D / 2),
    'ABC59': dict(src='B (59), p. 8', expr="i Delta_{A,B,C} -> A(y), B(y), C(y): no ln(aa') in B, C"),
    'delta60': dict(src="B (60), p. 8, applied to i Delta_cf (a -> 1, flat operator; cf. (41) with a = 1)",
                    expr=sp.Integer(1),
                    note="coefficient sigma in d_0 d'_0 i Delta_cf = sigma i delta^D + (naive); equivalently "
                         "d^2 i Delta_cf = sigma i delta^D, d_0^2 i Delta_cf = Lap i Delta_cf - sigma i delta^D"),
    # (104): -iM^2_3ptcross = kappa~^2 { ... + c2 d_i[d_i iDcf (d_0^2 + d'_0^2) iDA]
    #        + c5 d_0[d_0 iDcf d'_0^2 (iDA - iDC)] + c6 d'_0[d'_0 iDcf d_0^2 (iDA - iDC)] + ... }
    'c104': dict(src='B (104), p. 13', expr=(-sp.Symbol('C1'), sp.Symbol('C4'), sp.Symbol('C4')),
                 note='coefficients of terms 2, 5, 6; the other 9 terms carry Lap, Lap\', d_i or d\'_i on '
                      'i Delta_A or only i Delta_B, so they have no ln(aa\') part'),
    'pref104': dict(src='B (104), p. 13', expr=kt**2, note='overall prefactor kappa~^2 (normalization not audited here)'),
    'C105': dict(src='B (105), p. 13', expr={'C1': sp.Integer(4), 'C2': 4 * (D - 2) / (D - 3),
                                            'C3': 4 / (D - 3), 'C4': 4 * (D - 1) / (D - 3)}),
    # (73): (a' d_0 + a d'_0) f = c73a H a a' f + c73b Lap I[f] / H
    'c73': dict(src='B (73), p. 11 (= KW07 (I.86))', expr=(-(D - 1), sp.Rational(1, 2))),
    # (74): (a d_0 + a' d'_0) f = c74a H (a+a')^2 y f' + c74b H a a' f + c74c Lap I[f] / H
    'c74': dict(src='B (74), p. 11 (= KW07 (I.88))', expr=(sp.Integer(1), D - 1, -sp.Rational(1, 2))),
    # (83) as printed (first term WITHOUT H^2) and the dimensionally consistent variant (with H^2)
    'c83': dict(src='B (83), p. 12', expr=dict(h2_first_term=sp.Integer(0)),
                note="d_0 d'_0[(aa')^n f] = (aa')^n{ (1/2)(a+a')^2[(D-1)y f' + y^2 f''] + (1/2)(a^2+a'^2)[Box f + H^2 y f'] "
                     "+ [n^2 - (D-1)(n - (D-2)/2)] H^2 aa' f + (1/2)[n - (D-2)/2] Lap I[f] - Lap f };"
                     " printed first term has no H^2 (h2_first_term = 0 means 'as printed')"),
    'I84': dict(src='B (84), p. 12', expr="I[f](y) = int^y dy' f(y')  (integration variable y)"),
}

PRINTED_TARGETS = {
    '109': dict(src='B (109), p. 14', nonlocal_=-4 * E2, local=sp.Integer(0)),
    '110': dict(src='B (110), p. 14 (3H^2/(2pi^2) = 12 k)', nonlocal_=12 * (2 * G1 + 2 * T5b + T5c),
                local=sp.Integer(0)),
    '111': dict(src='B (111), p. 14', nonlocal_=12 * (2 * G1 + 2 * T6b + T6c), local=sp.Integer(0)),
    '112': dict(src='B (112), p. 14 ("only nonlocal pieces")',
                nonlocal_=24 * (5 * G1 + 2 * G1y) + 24 * G2y - 12 * E1I - 4 * E2, local=sp.Integer(0)),
    # Table II: coefficient of kappa~^2 H^4/(4 pi)^4, functions of x = y/4
    'TableII': dict(src='B Table II, p. 15',
                    rows={"(aa')^3 H^4": -144 / x, "(aa')^2(a^2+a'^2) H^4": -192 / x,
                          "(aa')^2 H^2 Lap": -24 * sp.log(x), "(aa')(a^2+a'^2) H^2 Lap": -8 / x}),
    '75': dict(src='B (75), p. 11', expr=H**2 / (4 * sp.pi)**2 / x),
}

if __name__ == '__main__':
    print('== INPUTS ==')
    for kk, v in INPUTS.items():
        print(f"  {kk:8s} [{v['src']}]  {v['expr']}" + (f"   ({v['note']})" if 'note' in v else ''))
    print('== PRINTED TARGETS (not inputs) ==')
    for kk, v in PRINTED_TARGETS.items():
        print(f"  {kk:8s} [{v['src']}]")
        for f in ('nonlocal_', 'local', 'expr', 'rows'):
            if f in v:
                print(f"      {f.rstrip('_')}: {v[f]}")
