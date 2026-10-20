"""printed_inputs.py -- every printed input used by T33, as sympy objects with its source.

Purpose
    Single place for the printed inputs of task T33 (Paper C: validity of the simplification (54) for
    the conformally coupled mode, full k dependence).  derived.assemble(inputs) takes a dictionary built
    from these objects (default_inputs()) and recomputes every T33 target, so that corrected inputs
    found by other tasks can be propagated mechanically.

Sources (read from page renders of arXiv v3, 150-300 dpi; not from pdftotext)
    Paper C = S. Boran, E. O. Kahya, S. Park, arXiv:1708.01831v3 [gr-qc] (arXiv stamp 10 Jul 2018)
              = Phys. Rev. D 96, 105003 (2017).  Pages 4-7 (equations), 10-11 (Tables I-III).
    The Erratum (PRD 98, 029903) changes, among the inputs used here, only the Table III header
    (kappa~~^2) and Table III row 1 (= 0); both are already in v3.

Inputs used (and only these; (56) is NOT used):
    TABLES['I'], ['II'], ['III']   all rows of C Tables I-III (pp. 10-11), including the nabla^2 rows.
    WEIGHTS                        Appendix-A sentence (p. 10): Table I in units of
                                   kappa~^2 = ((D-2)/(8(D-1)))^2 kappa^2, Table III in units of
                                   kappa~~^2 = ((D-2)/(8(D-1))) kappa^2 (as functions of D; D = 4 used).
    TREE_MODE                      (23): u0(eta,k) = exp(-i k eta)/sqrt(2k).
    RULE_47                        (47): Box/H^2 -> -[a^2 d_a^2 + 4 a d_a + k^2/(a^2 H^2)],  (48) Lap -> -k^2.
    LHS_27_PRINTED                 (27): [d_t^2 + 3H d_t + k^2/a^2] u1 = -(1/a^2) int ... (coefficient 3).
    LHS_FROM_26                    (26): (-d_eta^2 - k^2) u1 = int ...  -> in t: coefficient 1 (derived in
                                   derived.py / notes; listed here as the 'corrected variant').
    EQ20, EQ26, EQ52, EQ53, EQ55   strings, for documentation.
    TABLE_III_ROW1_PRE_ERRATUM     variant (Paper B Table X row 1 = 2 ln x/x), used only as a variant.

Row format
    (label, monomials, n_box, n_lap, coeffs, lnaa_coeffs)
      monomials  : list of (p, q) for a^p a'^q  [(aa')^2(a^2+a'^2) -> (4,2),(2,4)]
      n_box      : power of Box/H^2 acting on f(x) (scale factors stand to the LEFT)
      n_lap      : power of nabla^2/H^2 acting on f(x)
      coeffs     : {f: c} with f in {'lnx/x', '1/x', 'lnx'}
      lnaa_coeffs: {f: c} for the explicit ln(a a') factor (it stands to the left as well)
    Every operator is written as H^4 (Box/H^2)^n_box (nabla^2/H^2)^n_lap.  Table II row 11 is printed
    as (aa')^2 H^2 nabla^2 Box^2 (mass dimension 8, not 4); in units H = 1 its value does not depend on
    how the dimension is repaired (H^2 or 1/H^2), so it is entered as n_box = 2, n_lap = 1.

Runtime: import only (< 1 s).  Running it prints the inputs.
"""
import sympy as sp

R = sp.Rational
D = sp.Symbol('D')

AA3 = [(3, 3)]
AA2S = [(4, 2), (2, 4)]
AA2 = [(2, 2)]
AA1S = [(3, 1), (1, 3)]
AA1 = [(1, 1)]

# ------------------------------------------------------------------------------------------------
# Table I (C p. 10): All Finite Nonlocal "conformal" contributions, Coeff. of kappa~^2 H^4/(4 pi)^4
# ------------------------------------------------------------------------------------------------
TABLE_I = [
    ("(aa')^3 Box^3/H^2",            AA3,  3, 0, {'lnx/x': R(9, 5)}, {}),
    ("(aa')^3 Box^2",                AA3,  2, 0, {'lnx/x': R(9), '1/x': R(-21, 5)}, {}),
    ("(aa')^3 H^2 Box",              AA3,  1, 0, {'lnx/x': R(-267, 5), '1/x': R(51)}, {}),
    ("(aa')^3 H^4",                  AA3,  0, 0, {'lnx/x': R(258, 5), '1/x': R(-549, 5)}, {}),
    ("(aa')^2(a^2+a'^2) Box^3/H^2",  AA2S, 3, 0, {'lnx/x': R(-9, 10)}, {}),
    ("(aa')^2(a^2+a'^2) Box^2",      AA2S, 2, 0, {'lnx/x': R(-99, 10), '1/x': R(-9, 10)}, {}),
    ("(aa')^2(a^2+a'^2) H^2 Box",    AA2S, 1, 0, {'lnx/x': R(36), '1/x': R(-51, 2)}, {}),
    ("(aa')^2(a^2+a'^2) H^4",        AA2S, 0, 0, {'lnx/x': R(-108, 5), '1/x': R(174, 5)}, {}),
    ("(aa')^2 H^2 Lap",              AA2,  0, 1, {'lnx/x': R(128, 5), '1/x': R(166, 5)}, {}),
    ("(aa')^2 Lap Box",              AA2,  1, 1, {'lnx/x': R(-64, 5)}, {}),
    ("(aa')(a^2+a'^2) H^2 Lap",      AA1S, 0, 1, {'lnx/x': R(-4), '1/x': R(-2)}, {}),
    ("(aa')(a^2+a'^2) Lap Box",      AA1S, 1, 1, {'lnx/x': R(2), '1/x': R(2)}, {}),
    ("(aa') Lap^2",                  AA1,  0, 2, {}, {}),                          # printed 0
]

# ------------------------------------------------------------------------------------------------
# Table II (C p. 11): All Finite Nonlocal "kinetic" contributions, Coeff. of kappa^2 H^4/(4 pi)^4
# ------------------------------------------------------------------------------------------------
TABLE_II = [
    ("(aa')^3 Box^3/H^2",            AA3,  3, 0, {'lnx/x': R(1, 3)}, {}),
    ("(aa')^3 Box^2",                AA3,  2, 0, {'lnx/x': R(-3, 2)}, {}),
    ("(aa')^3 H^2 Box",              AA3,  1, 0, {'lnx/x': R(25), '1/x': R(-3, 2)}, {}),
    ("(aa')^3 H^4",                  AA3,  0, 0, {'lnx/x': R(-44), '1/x': R(-26)}, {'1/x': R(-30)}),
    ("(aa')^2(a^2+a'^2) Box^3/H^2",  AA2S, 3, 0, {'lnx/x': R(-1, 6)}, {}),
    ("(aa')^2(a^2+a'^2) Box^2",      AA2S, 2, 0, {'lnx/x': R(7, 6), '1/x': R(-1, 6)}, {}),
    ("(aa')^2(a^2+a'^2) H^2 Box",    AA2S, 1, 0, {'lnx/x': R(1, 3), '1/x': R(5, 6)}, {}),
    ("(aa')^2(a^2+a'^2) H^4",        AA2S, 0, 0, {'lnx/x': R(-4), '1/x': R(-7, 2)}, {}),
    ("(aa')^2 H^2 Lap",              AA2,  0, 1, {'lnx/x': R(4), '1/x': R(-14)}, {'lnx': R(9), '1/x': R(20)}),
    ("(aa')^2 Lap Box",              AA2,  1, 1, {'lnx/x': R(8, 3), '1/x': R(1, 3)}, {}),
    ("(aa')^2 H^2 Lap Box^2 [dim 8]", AA2, 2, 1, {'lnx/x': R(1, 3)}, {}),
    ("(aa')(a^2+a'^2) H^2 Lap",      AA1S, 0, 1, {'lnx/x': R(22, 3), '1/x': R(-67, 6)}, {'1/x': R(12)}),
    ("(aa')(a^2+a'^2) Lap Box",      AA1S, 1, 1, {'lnx/x': R(-11, 3), '1/x': R(4, 6)}, {}),
    ("(aa') Lap^2",                  AA1,  0, 2, {'lnx': R(-1), '1/x': R(16, 3)}, {'lnx': R(2), '1/x': R(-2)}),
]

# ------------------------------------------------------------------------------------------------
# Table III (C p. 11): All Finite Nonlocal "cross" contributions, Coeff. of kappa~~^2 H^4/(4 pi)^4
# (v3 header and row 1 = 0 are Erratum item 3)
# ------------------------------------------------------------------------------------------------
TABLE_III = [
    ("(aa')^3 Box^3/H^2",            AA3,  3, 0, {}, {}),                          # printed 0 (v3 = Erratum)
    ("(aa')^3 Box^2",                AA3,  2, 0, {'lnx/x': R(-27)}, {}),
    ("(aa')^3 H^2 Box",              AA3,  1, 0, {'lnx/x': R(-378), '1/x': R(-59)}, {}),
    ("(aa')^3 H^4",                  AA3,  0, 0, {'lnx/x': R(608), '1/x': R(-436)}, {}),
    ("(aa')^2(a^2+a'^2) Box^3/H^2",  AA2S, 3, 0, {'lnx/x': R(1)}, {}),
    ("(aa')^2(a^2+a'^2) Box^2",      AA2S, 2, 0, {'lnx/x': R(-28), '1/x': R(1)}, {}),
    ("(aa')^2(a^2+a'^2) H^2 Box",    AA2S, 1, 0, {'lnx/x': R(178), '1/x': R(-26)}, {}),
    ("(aa')^2(a^2+a'^2) H^4",        AA2S, 0, 0, {'lnx/x': R(-252), '1/x': R(-66)}, {}),
    ("(aa')^2 H^2 Lap",              AA2,  0, 1, {'lnx': R(-24), 'lnx/x': R(-142, 3), '1/x': R(508, 3)}, {}),
    ("(aa')^2 Lap Box",              AA2,  1, 1, {'lnx/x': R(76, 3)}, {}),
    ("(aa')(a^2+a'^2) H^2 Lap",      AA1S, 0, 1, {'lnx/x': R(-24), '1/x': R(58)}, {}),
    ("(aa')(a^2+a'^2) Lap Box",      AA1S, 1, 1, {'lnx/x': R(12), '1/x': R(4)}, {}),
    ("(aa') Lap^2",                  AA1,  0, 2, {'1/x': R(4)}, {}),
]
# pre-erratum row 1 of the cross table (Paper B Table X row 1 = 2 ln x/x); used only as a variant
TABLE_III_ROW1_PRE_ERRATUM = {'lnx/x': R(2)}

TABLES = {'I': TABLE_I, 'II': TABLE_II, 'III': TABLE_III}

# Appendix-A sentence (C p. 10) -- weights relative to kappa^2, as functions of D
WEIGHTS = {'I': ((D - 2)/(8*(D - 1)))**2, 'II': sp.Integer(1), 'III': (D - 2)/(8*(D - 1))}

# (23) tree mode function, (47)/(48) operator rules, (27)/(26) left-hand sides (documentation + data)
TREE_MODE = dict(src='C (23), p. 4', expr='u0(eta,k) = exp(-i k eta)/sqrt(2k)',
                 ratio_in_w='exp(i w), w = k/(H a\')')          # u0(eta')/u0(0) with eta' = -1/(H a')
RULE_47 = dict(src='C (47)-(48), p. 7', expr="Box/H^2 -> -[a^2 d_a^2 + 4 a d_a + k^2/(a^2 H^2)],  Lap -> -k^2",
               coeff_a2d2=sp.Integer(1), coeff_ad=sp.Integer(4), coeff_k2=sp.Integer(1))
LHS_27_PRINTED = dict(src='C (27), p. 5', expr='[d_t^2 + 3 H d_t + k^2/a^2] u1 = -(1/a^2) int d eta\' u0 int d^3x\' M1^2 e^{ik.(x\'-x)}',
                      friction=sp.Integer(3), source_prefactor_power=sp.Integer(-2))
LHS_FROM_26 = dict(src='C (26), p. 4 (converted to t in T33)', expr='(-d_eta^2 - k^2) u1 = int d eta\' u0 int d^3x\' M1^2 e^{ik.(x\'-x)}',
                   friction=sp.Integer(1), source_prefactor_power=sp.Integer(-2))
EQ20 = 'C (20), p. 4: SK equation, int_{eta_i}^0 d eta\' int d^3x\' {M^2_{++} + M^2_{+-}} Phi(x\'), eta_i = -1/H (a(eta_i) = 1)'
EQ52 = 'C (52), p. 7: int d^3x\' theta(Deta-Dx) F e^{ik.(x\'-x)} = 4 pi theta(Deta) int_0^Deta dr r^2 F sin(k Dx)/(k Dx)  [Dx = r]'
EQ53 = 'C (53), p. 7: = 4 pi theta(Deta) Deta^3 int_0^1 dz z^2 F(aa\'(1/a\'-1/a)^2(1-z^2)/4) sin(k Deta z)/(k Deta z)'
EQ55 = "C (55), p. 7: -u0(0,k) i H^8 a^(4-K)/(4pi)^4 (Box/H^2)^N int d eta' a'^K int d^3x' {f(y++/4) - f(y+-/4)}"
A_INIT = sp.Integer(1)          # C (20): eta_i = -1/H  ->  a(eta_i) = 1


def default_inputs():
    """The printed inputs, as the dictionary consumed by derived.assemble()."""
    return {
        'tables': {t: [tuple(r) for r in rows] for t, rows in TABLES.items()},
        'weights': dict(WEIGHTS),
        'D': 4,
        'friction': {'printed': LHS_27_PRINTED['friction'], 'derived': LHS_FROM_26['friction']},
        'tree_mode': 'CC',          # u0(eta')/u0(0) = exp(i w); 'MMC' would be (1 - i w) exp(i w)
        'NMAX': 6,
        'a_init': A_INIT,
    }


if __name__ == '__main__':
    for t, rows in TABLES.items():
        print(f"Table {t}  (weight {WEIGHTS[t]} -> {sp.nsimplify(WEIGHTS[t].subs(D, 4)) if hasattr(WEIGHTS[t], 'subs') else WEIGHTS[t]} at D=4)")
        for i, (lab, mono, nb, nl, cf, cl) in enumerate(rows, 1):
            extra = f"  + ln(aa') x {cl}" if cl else ''
            print(f"  {i:2d}. {lab:34s} monomials={mono} n_box={nb} n_lap={nl}  {cf}{extra}")
    print('Table III row 1, pre-erratum variant:', TABLE_III_ROW1_PRE_ERRATUM)
    print(TREE_MODE)
    print(RULE_47)
    print(LHS_27_PRINTED)
    print(LHS_FROM_26)
