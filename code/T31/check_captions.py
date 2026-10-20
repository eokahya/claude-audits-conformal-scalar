"""check_captions.py -- normalization of the captions of Tables VIII-X and of their column unit.

Purpose
    Symbolic bookkeeping (sympy) of the factors i, signs, (4 pi) powers, H powers and coupling ratios
    between the self-mass tables I-III, the key-integral header of Tables IV-VII, the r.h.s. of the
    mode equation under (54), the caption of Tables VIII-X and their column unit, plus a mass-dimension
    count.  Checks Erratum item 4 ((4 pi)^2 -> (4 pi)^4 in the captions of Tables VIII and X).
Method
    (1) -i M^2 contains (w kappa^2 H^4/(4 pi)^4) c(x) a^p a'^K H^4 (Box/H^2)^N  [Tables I-III headers,
        operator written as H^4 (Box/H^2)^N], so M1^2 = i w H^8/(4 pi)^4 c a^p a'^K (Box/H^2)^N.
        Under (54): r.h.s. = -(u0/a^2) int d^4x' M1^2 ;  int d^4x' a'^K Delta f = (16 pi^2 i/H^4) S_K[f]
        (header of Tables IV-VII).  Hence r.h.s. = u0 (H^4/(4 pi)^2) w c a^(p-2) Dop^N S_K[f].
    (2) The caption -(u0/a^2) (i H^8/(4 pi)^P) int d^4x' (Ext. opr) [f(++)-f(+-)] divided by the column
        unit u0 H^4/(4 pi)^2 gives (4 pi)^(4-P) a^(p-2) Dop^N S_K[f] if (Ext. opr) = c a^p a'^K (Box/H^2)^N
        (dimensionless); with the listed operator (which carries H^4) an extra H^4 appears.
    (3) Mass dimensions: [H] = 1, [kappa] = -1, [u0] = -1/2, [d^4x'] = -4, [M^2] = 6 (from (9)),
        [M1^2] = 8, [u1] = [u0] + 2, [r.h.s. of (27)] = [u1] + 2.
Expected result: P = 4 gives factor 1 (caption consistent with the column unit; P = 2 gives (4 pi)^2);
    dimension of the caption = dimension of the r.h.s. only for the dimensionless reading of (Ext. opr);
    the coupling ratio is NOT in the caption (Table VIII includes 1/144, Table X omits 1/12).
Runtime: < 1 s.
"""
import sympy as sp

i = sp.I
H, kap, u0, w, c, a, S, P = sp.symbols('H kappa u0 w c a S P', positive=True)
pi = sp.pi

# (1) chain from Tables I-III to the r.h.s.
minus_iM2_over_kappa2 = w*H**4/(4*pi)**4*c*H**4          # times a^p a'^K (Box/H^2)^N f
M1sq = i*minus_iM2_over_kappa2                           # M^2 = i (-iM^2); M1^2 = coefficient of kappa^2
int_d4x = 16*pi**2*i/H**4*S                              # int d^4x' a'^K Delta f = (16 pi^2 i/H^4) S_K[f]
rhs = sp.simplify(-(u0/a**2)*M1sq*int_d4x)               # times a^p Dop^N (acting on S)
unit = u0*H**4/(4*pi)**2
print("(1) r.h.s. / [u0 H^4/(4 pi)^2] =", sp.simplify(rhs/unit), "  (times a^p Dop^N; i.e. w c a^(p-2) Dop^N S_K)")

# (2) caption with (4 pi)^P
for reading, extop in (("dimensionless (Ext. opr) = c a^p a'^K (Box/H^2)^N", c),
                       ("listed (Ext. opr) = c a^p a'^K H^4 (Box/H^2)^N", c*H**4)):
    for Pv in (4, 2):
        cap = -(u0/a**2)*i*H**8/(4*pi)**Pv*extop*int_d4x
        print(f"(2) caption (4 pi)^{Pv}, {reading}: entry factor = {sp.simplify(cap/unit)}"
              f"   [derived entry: w c S/a^2 * a^p]")

# erratum item 4
f4 = sp.simplify((-(u0/a**2)*i*H**8/(4*pi)**4*c*int_d4x)/unit)
f2 = sp.simplify((-(u0/a**2)*i*H**8/(4*pi)**2*c*int_d4x)/unit)
print("    ratio caption(4pi)^2 / caption(4pi)^4 =", sp.simplify(f2/f4), " -> Erratum item 4 ((4 pi)^4) is required by the column unit")

# (3) dimensions
dim = {'H': 1, 'kappa': -1, 'u0': sp.Rational(-1, 2), 'd4x': -4}
dim_M2 = 6                       # from (9): [d^2 phi] = [phi] + 2 = -4 + [M^2] + [phi]
dim_M1 = dim_M2 + 2              # M^2 = kappa^2 M1^2
dim_u1 = dim['u0'] + 2           # u = u0 + kappa^2 u1
dim_rhs = dim_u1 + 2             # d_t^2 u1
dim_unit = dim['u0'] + 4         # u0 H^4/(4pi)^2
dim_caption_dimless = dim['u0'] + 8 + dim['d4x'] + 0
dim_caption_listed = dim['u0'] + 8 + dim['d4x'] + 4
dim_M1_tables = 4 + 4            # H^4 (header) * listed operator (dimension 4)
print(f"(3) [M1^2] = {dim_M1} (from (9)); Tables I-III give H^4 x listed operator: {dim_M1_tables}")
print(f"    [r.h.s. of (27)] = {dim_rhs};  [column unit u0 H^4/(4pi)^2] = {dim_unit}")
print(f"    [caption], dimensionless (Ext. opr): {dim_caption_dimless};  listed (Ext. opr): {dim_caption_listed}")
print("    -> the caption matches the r.h.s. and the column unit only with the dimensionless reading of (Ext. opr)"
      if (dim_caption_dimless == dim_rhs == dim_unit and dim_caption_listed != dim_rhs) else "    -> MISMATCH")
print("(4) the caption contains no coupling ratio w: Table VIII entries include w = 1/144 (check_rows ratios),")
print("    Table X entries do not include w = 1/12; the (56)-form uses VIII + IX + X/12 (check_variants (8)).")
