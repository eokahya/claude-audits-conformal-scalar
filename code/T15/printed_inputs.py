"""printed_inputs.py -- printed inputs and printed targets of task T15, as sympy objects.

Paper B = Boran, Kahya, Park, arXiv:1704.05880v3 (pp. 6-11, read from 200 dpi page renders).
Task T15: the k ln(aa') part of i Delta_A in terms 1-4 of (B.62): (B.68)-(B.75) and Table I.

INPUTS          equations the derivation is allowed to use (each with its source).
PRINTED_TARGETS printed values the derivation is compared with.  They are NEVER used
                as inputs; they live here only so that compare() in derived.py can read them.

Basis symbols used for the targets (all at D = 4; every symbol stands for the full
operator expression, the operator acting on the function to its right):
    B1  = (aa')^3 H^4 F(y)                 B1L = ln(aa') * B1
    B2  = (aa')^2 H^2 Lap I[F](y)          B2L = ln(aa') * B2
    B3  = (aa')^2 H^2 Lap F(y)             B3L
    B3y = (aa')^2 H^2 Lap [y F'(y)]        B3yL
    B4  = (aa')(a^2+a'^2) H^2 Lap F(y)     B4L
    B4y = (aa')(a^2+a'^2) H^2 Lap [y F'(y)] B4yL
    B5  = (aa') Lap^2 I[F](y)              B5L
    B6  = (aa') Lap^2 F(y)                 B6L
    P3  = H^2 (aa') a'^2 Lap F,   Q3 = H (aa') a' d'_0 Lap F     (P3L, Q3L with ln(aa'))
    P4  = H^2 (aa') a^2  Lap F,   Q4 = H (aa') a  d_0  Lap F     (P4L, Q4L)
Nonlocal expressions are in units of kappa^2 k with k -> H^2/(8 pi^2) (D = 4).
Local expressions are in units of i kappa^2 k with structure symbols
    LaBox = ln(aa') a^2 Box delta^4,  LHad0 = ln(aa') H a d_0 delta^4,
    LLap  = ln(aa') Lap delta^4,      LH2a2 = ln(aa') H^2 a^2 delta^4,  H2a2 = H^2 a^2 delta^4.

Run `python3 printed_inputs.py` to print everything.
"""
import sympy as sp

D, H = sp.symbols('D H', positive=True)
y, x = sp.symbols('y x', positive=True)
L = sp.Symbol('L')  # ln(aa')

BASIS = sp.symbols('B1 B2 B3 B3y B4 B4y B5 B6 P3 Q3 P4 Q4')
B1, B2, B3, B3y, B4, B4y, B5, B6, P3, Q3, P4, Q4 = BASIS
LOC = sp.symbols('LaBox LHad0 LLap LH2a2 H2a2 Had0')
LaBox, LHad0, LLap, LH2a2, H2a2, Had0 = LOC

INPUTS = {
    'k45': dict(src='B (45), p. 6', expr=H**(D - 2) / (4 * sp.pi)**(D / 2) * sp.gamma(D - 1) / sp.gamma(D / 2),
                note='i Delta_A = A(y) + k ln(aa\'); k -> H^2/(8 pi^2) at D = 4 (stated after (68))'),
    'box55': dict(src='B (55), p. 7', expr='Box = -a^-2 d_0^2 - (D-2) H a^-1 d_0 + a^-2 Lap'),
    'rules56': dict(src='B (56), p. 8', expr="d'_i = -d_i, Lap' = Lap, d^2 = -d_0^2 + Lap"),
    'F58': dict(src='B (58) (= (32)), p. 8',
                expr=H**(D - 2) / (4 * sp.pi)**(D / 2) * sp.gamma(D / 2 - 1) * (4 / y)**(D / 2 - 1),
                note='i Delta_cf = Gamma(D/2-1)/(4pi)^(D/2) (4/Dx^2)^(D/2-1) = (aa\')^(D/2-1) F(y): '
                     'a FLAT function of Delta x'),
    'F_norm': dict(src='B (58)', expr=H**(D - 2) / (4 * sp.pi)**(D / 2) * sp.gamma(D / 2 - 1) * 4**(D / 2 - 1)),
    'F_power': dict(src='B (58)', expr=1 - D / 2),
    'delta60': dict(src='B (60), p. 8 (with (41) / flat propagator equation)', expr=sp.Integer(1),
                    note="d_0 d'_0 i Delta_cf = i delta^D - Lap i Delta_cf exactly (flat d^2 i Delta_cf = i delta^D); "
                         "coefficient of i delta^D"),
    # (62): -iM^2_3ptK = kappa^2 { s1 d_i d'_i[iDA d_i d'_i iDcf] + s2 d_0 d'_0[iDA d_0 d'_0 iDcf]
    #                              + s3 d_i d'_0[...] + s4 d_0 d'_i[...] + (B, C terms) }
    's62': dict(src='B (62), p. 8', expr=(sp.Integer(-1), sp.Symbol('C_A'), sp.Integer(-1), sp.Integer(-1)),
                note='signs/coefficients of terms 1-4'),
    'CA63': dict(src='B (63), p. 8', expr=(D - 1) / (D - 3)),
    # (73): (a' d_0 + a d'_0) f = c73a H a a' f + c73b Lap I[f] / H
    'c73': dict(src='B (73), p. 11 (= KW07 (I.86))', expr=(-(D - 1), sp.Rational(1, 2))),
    # (74): (a d_0 + a' d'_0) f = c74a H (a+a')^2 y f' + c74b H a a' f + c74c Lap I[f] / H
    'c74': dict(src='B (74), p. 11 (= KW07 (I.88))', expr=(sp.Integer(1), D - 1, -sp.Rational(1, 2))),
    'I84': dict(src='B (84), p. 12', expr="I[f](y) = int^y dy' f(y')  (integration variable y)"),
}

PRINTED_TARGETS = {
    '68': dict(src='B (68), p. 10', nonlocal_=-L * B6, local=sp.Integer(0)),
    '69': dict(src='B (69), p. 10',
               nonlocal_=-(24 + 15 * L) * B1 + (6 + sp.Rational(9, 2) * L) * B2,
               local=3 * LaBox + 6 * LHad0 - 6 * LH2a2 - 3 * LLap),
    '70': dict(src='B (70), p. 10 (Lap read as acting on the whole bracket, as (72) requires)',
               nonlocal_=(1 - 2 * L) * (P3 + Q3), local=LLap),
    '71': dict(src='B (71), p. 10', nonlocal_=(1 - 2 * L) * (P4 + Q4), local=LLap),
    '72': dict(src='B (72), p. 10',
               nonlocal_=(-15 * (sp.Rational(8, 5) + L) * B1 + sp.Rational(9, 2) * (sp.Rational(4, 3) + L) * B2
                          - (-sp.Rational(1, 2) + L) * (6 * B3 + 4 * B3y)
                          - (-sp.Rational(1, 2) + L) * (2 * B4 + 2 * B4y)
                          + (-sp.Rational(1, 2) + L) * B5 - L * B6),
               local=3 * LaBox + 6 * LHad0 - 6 * LH2a2 - LLap),
    '75': dict(src='B (75), p. 11', expr=H**2 / (4 * sp.pi)**2 / x),
    # Table I: coefficient of kappa^2 H^4/(4pi)^4, functions of x = y/4
    'TableI': dict(src='B Table I, p. 11',
                   rows={'(aa\')^3 H^4': -48 / x - L * 30 / x,
                         '(aa\')^2 H^2 Lap': 12 * sp.log(x) - 10 / x + L * (9 * sp.log(x) + 20 / x),
                         '(aa\')(a^2+a\'^2) H^2 Lap': -6 / x + L * 12 / x,
                         '(aa\') Lap^2': -sp.log(x) + L * (2 * sp.log(x) - 2 / x)}),
}

if __name__ == '__main__':
    print('== INPUTS ==')
    for kk, v in INPUTS.items():
        print(f"  {kk:10s} [{v['src']}]  {v['expr']}" + (f"   ({v['note']})" if 'note' in v else ''))
    print('== PRINTED TARGETS (not inputs) ==')
    for kk, v in PRINTED_TARGETS.items():
        print(f"  {kk:7s} [{v['src']}]")
        for f in ('nonlocal_', 'local', 'expr', 'rows'):
            if f in v:
                print(f"      {f.rstrip('_')}: {v[f]}")
