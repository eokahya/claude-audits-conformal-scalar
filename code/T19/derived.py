"""derived.py -- T19 targets recomputed from an inputs dictionary (assemble) and compared
with the printed values (compare).

Purpose
    Recompute the k ln(aa') ("logarithm") part of terms 2, 5, 6 of Paper B (B.104) --
    targets (B.109)-(B.112) and Table II -- from printed_inputs.INPUTS, so that corrected
    inputs can be propagated later by calling assemble() again.

Derivation encoded here (full derivation: notes/chapters/T19.tex)
    G = i Delta_cf is a flat function of x - x' with d^2 G = sigma i delta^D (sigma = 1), hence
    exactly (distributions, general D):
        d_0^2 G = Lap G - sigma i delta^D,     d'_0^2 G = Lap G - sigma i delta^D.
    L = ln(aa'):  d_0^2 L = H^2 a^2,  d'_0^2 L = H^2 a'^2,  Lap L = 0, d_i L = 0.
    Log parts (i Delta_A -> k L; i Delta_B, i Delta_C have no L):
        term 2:  c2 d_i[d_i G (d_0^2 + d'_0^2) k L]   = c2 k H^2 (a^2 + a'^2) Lap G
        term 5:  c5 d_0[d_0 G d'_0^2 k L]             = c5 k H^2 a'^2 d_0^2 G
        term 6:  c6 d'_0[d'_0 G d_0^2 k L]            = c6 k H^2 a^2 d'_0^2 G
    Sum / (pref k H^2):  [(c2 + c6) a^2 + (c2 + c5) a'^2] (aa')^(D/2-1) Lap F  -  sigma i (c5 + c6) a^2 delta^D.
    With (B.105): c2 = -C1 = -4, c5 = c6 = C4 = 4(D-1)/(D-3):
        nonlocal = 8/(D-3) kappa~^2 k H^2 (aa')^(D/2-1)(a^2+a'^2) Lap F,
        local    = -8 i (D-1)/(D-3) kappa~^2 k H^2 a^2 delta^D.

    assemble(inputs) keys (all optional; defaults from printed_inputs.INPUTS):
        'c104' (c2, c5, c6)  'C105' dict  'delta60'  'k45'  'F_norm'  'F_power'  'pref104'
    returns a dict with the general-D coefficients, the D = 4 term-by-term basis expressions
    (comparable with (109)-(111)), the D = 4 total (comparable with (112)) and Table II.

    explicit(expr) maps a basis expression (D = 4, F = F_norm y^F_power) to an explicit
    function of (a, a', y) [no derivative operators left], which makes every comparison exact.

Expected result (python3 derived.py)
    (109) confirmed; (110), (111), (112) and Table II disagree with the derivation;
    printed (110)/(111) are dimensionally inconsistent (third term); printed (112) =
    printed (109) + [(110)+(111) without their third terms, with a<->a' as printed, via (74)];
    printed Table II = printed (112) evaluated with d/dx and int dx (x = y/4) while explicit
    factors of y are kept; derived Table II: only (aa')(a^2+a'^2)H^2 Lap : 16/x; a local term
    -24 i kappa~^2 k H^2 a^2 delta^4 (k = H^2/8pi^2) is missing from (112).

SEQUENTIAL PASS (corrected inputs)
    CORRECTED_INPUTS replaces the printed overall prefactor kappa~^2 of (B.104) by kappa kappa~
    = (D-2) kappa^2/(8(D-1)) (ledger T18-1).  No other T19 input is changed by the ledger
    (T16-3, the H^2 of (B.83), concerns only the paper-route cross-check, which already used
    the corrected (B.83)).  corrected_outputs() returns the final results that later tasks use;
    seq_compare() prints them and the T18 hidden-delta cross-check.

Runtime  ~2 s.
"""
import sympy as sp
import printed_inputs as PI

D, H, x, y, kt = PI.D, PI.H, PI.x, PI.y, PI.kt
(G1, G1y, G2, G2y, E1, E1I, E2, Z2, T5b, T5bc, T5c, T5cc, T6b, T6bc, T6c, T6cc) = PI.BASIS
LH2a2 = PI.LH2a2
u, v = sp.symbols('a ap', positive=True)       # a, a'
ROWS = ["(aa')^3 H^4", "(aa')^2(a^2+a'^2) H^4", "(aa')^2 H^2 Lap", "(aa')(a^2+a'^2) H^2 Lap"]


def default_inputs():
    return {k: v['expr'] for k, v in PI.INPUTS.items() if not isinstance(v['expr'], str)}


def assemble(inputs=None):
    inp = default_inputs()
    if inputs:
        inp.update(inputs)
    Cs = {sp.Symbol(k): val for k, val in inp['C105'].items()}
    c2, c5, c6 = [sp.sympify(c).subs(Cs) for c in inp['c104']]
    sig = inp['delta60']
    out = {'inputs': inp, 'c': (c2, c5, c6)}
    # ---------------- general D: units pref * k * H^2 ----------------
    out['nonlocal_a2_coef'] = sp.simplify(c2 + c6)    # multiplies (aa')^(D/2-1) a^2 Lap F
    out['nonlocal_ap2_coef'] = sp.simplify(c2 + c5)   # multiplies (aa')^(D/2-1) a'^2 Lap F
    out['local_coef'] = sp.simplify(-sig * (c5 + c6))  # multiplies i a^2 delta^D
    # ---------------- D = 4, basis of printed_inputs (units pref*k) ----------------
    c2_4, c5_4, c6_4 = [sp.simplify(c.subs(D, 4)) for c in (c2, c5, c6)]
    out['terms_D4'] = {
        '109': (c2_4 * E2, 0),
        # d_0^2[(aa')F] = a'[2H^2a^3 F + 2H a^2 d_0F + a d_0^2 F]; times H^2 a'^2:
        '110': (c5_4 * (2 * G1 + 2 * T5bc + T5cc), -sig * c5_4 * LH2a2),
        '111': (c6_4 * (2 * G1 + 2 * T6bc + T6cc), -sig * c6_4 * LH2a2),
    }
    out['terms_D4_Gform'] = {'110': f'{c5_4} * H^2 a\'^2 Lap[(aa\')F]  - {sig*c5_4} i H^2 a^2 delta',
                             '111': f'{c6_4} * H^2 a^2 Lap[(aa\')F]  - {sig*c6_4} i H^2 a^2 delta'}
    # canonical total (needs c5 = c6 for the (a^2+a'^2) form)
    a2c, ap2c = out['nonlocal_a2_coef'].subs(D, 4), out['nonlocal_ap2_coef'].subs(D, 4)
    if sp.simplify(a2c - ap2c) == 0:
        out['total_D4'] = (sp.simplify(a2c) * E2, sp.simplify(out['local_coef'].subs(D, 4)) * LH2a2)
    else:
        out['total_D4'] = None
    # ---------------- Table II (coefficient of pref H^4/(4pi)^4, functions of x = y/4) -------------
    k4 = sp.simplify(inp['k45'].subs(D, 4))
    Fn4 = sp.simplify(inp['F_norm'].subs(D, 4))
    p4 = inp['F_power'].subs(D, 4)
    out['k4'], out['Fn4'], out['p4'] = k4, Fn4, p4
    if out['total_D4'] is not None:
        out['TableII'] = to_table(out['total_D4'][0], k4, Fn4, p4, calculus='y')
        out['TableII_x'] = to_table(out['total_D4'][0], k4, Fn4, p4, calculus='x')
    return out


# ---------------------------------------------------------------------------------------------
def to_table(expr, k4, Fn4, p4, calculus='y'):
    """Rows of Table II from a basis expression in G1, G1y, G2, G2y, E1, E1I, E2 (units pref*k).
    calculus='y': consistent conversion (primes = d/dy, I = int dy, then y = 4x);
    calculus='x': F written as a function of x, primes = d/dx, I = int dx, explicit y -> 4x kept."""
    U = H**4 / (4 * sp.pi)**4
    Fy = Fn4 * y**p4
    if calculus == 'y':
        F_ = Fy.subs(y, 4 * x)
        yFp = (y * sp.diff(Fy, y)).subs(y, 4 * x)
        IF = sp.integrate(Fy, y).subs(y, 4 * x)
    else:
        Fx = Fy.subs(y, 4 * x)
        F_ = Fx
        yFp = 4 * x * sp.diff(Fx, x)
        IF = sp.integrate(Fx, x)
    e = sp.expand(expr)
    rows = {r: 0 for r in ROWS}
    rows[ROWS[0]] = e.coeff(G1) * F_ + e.coeff(G1y) * yFp
    rows[ROWS[1]] = e.coeff(G2) * F_ + e.coeff(G2y) * yFp
    rows[ROWS[2]] = e.coeff(E1) * F_ + e.coeff(E1I) * IF
    rows[ROWS[3]] = e.coeff(E2) * F_
    rest = e.subs({s: 0 for s in (G1, G1y, G2, G2y, E1, E1I, E2)})
    assert rest == 0, f'basis element without a Table II row: {rest}'
    # drop additive constants inside Lap rows (Lap const = 0); expand logs
    out = {}
    for r, f in rows.items():
        f = sp.expand(sp.expand_log(sp.simplify(k4 * f / U * H**0), force=True))
        if 'Lap' in r:
            f = sp.expand(f - f.as_independent(x, as_Add=True)[0])
        out[r] = sp.nsimplify(sp.simplify(f))
    return out


# ---------------------------------------------------------------------------------------------
def _ops(f):
    """explicit D = 4 forms of the naive derivatives of a function f(y) (f an expression in y)."""
    fp, fpp = sp.diff(f, y), sp.diff(f, y, 2)
    d0 = H * (u * (y - 2) + 2 * v) * fp
    d0p = H * (v * (y - 2) + 2 * u) * fp
    d00 = H**2 * (u * (y - 2) + 2 * v)**2 * fpp + 2 * H**2 * (u**2 * (y - 2) + u * v) * fp
    d0p0p = H**2 * (v * (y - 2) + 2 * u)**2 * fpp + 2 * H**2 * (v**2 * (y - 2) + u * v) * fp
    return d0, d0p, d00, d0p0p


def lap(g, Dv=4):
    """Lap acting on g(y; a, a'): H^2 [4(a-a')^2 g'' + 4 a a' y g'' + 2(D-1) a a' g']."""
    return H**2 * (4 * (u - v)**2 * sp.diff(g, y, 2) + 4 * u * v * y * sp.diff(g, y, 2)
                   + 2 * (Dv - 1) * u * v * sp.diff(g, y))


def explicit(expr, Fn4, p4):
    F = Fn4 * y**p4
    IF = sp.integrate(F, y)
    I2F = sp.integrate(IF, y)
    d0, d0p, d00, d0p0p = _ops(F)
    m = {G1: (u * v)**3 * H**4 * F, G1y: (u * v)**3 * H**4 * y * sp.diff(F, y),
         G2: (u * v)**2 * (u**2 + v**2) * H**4 * F, G2y: (u * v)**2 * (u**2 + v**2) * H**4 * y * sp.diff(F, y),
         E1: (u * v)**2 * H**2 * lap(F), E1I: (u * v)**2 * H**2 * lap(IF), E2: u * v * (u**2 + v**2) * H**2 * lap(F),
         Z2: u * v * lap(lap(I2F)),
         T5b: (u * v)**2 * H**3 * u * d0, T5bc: (u * v)**2 * H**3 * v * d0,
         T5c: u * v * H**2 * u**2 * F, T5cc: u * v * H**2 * v**2 * d00,
         T6b: (u * v)**2 * H**3 * v * d0p, T6bc: (u * v)**2 * H**3 * u * d0p,
         T6c: u * v * H**2 * v**2 * F, T6cc: u * v * H**2 * u**2 * d0p0p}
    return sp.expand(sp.sympify(expr).subs(m))


def table_explicit(rows, Fn4):
    """explicit (a, a', y) form, in units pref*k, of a Table II (functions of x, unit pref H^4/(4pi)^4)."""
    U = H**4 / (4 * sp.pi)**4
    k4 = H**2 / (8 * sp.pi**2)
    f = [sp.sympify(rows[r]).subs(x, y / 4) for r in ROWS]
    e = ((u * v)**3 * H**4 * f[0] + (u * v)**2 * (u**2 + v**2) * H**4 * f[1]
         + (u * v)**2 * H**2 * lap(f[2]) + u * v * (u**2 + v**2) * H**2 * lap(f[3]))
    return sp.expand(U * e / k4)


DIM = {G1: 6, G1y: 6, G2: 6, G2y: 6, E1: 6, E1I: 6, E2: 6, Z2: 6, T5b: 6, T5bc: 6, T5c: 4, T5cc: 6,
       T6b: 6, T6bc: 6, T6c: 4, T6cc: 6}   # mass dimension (F ~ mass^2, d_0 ~ mass, a, y dimensionless)


def dims(expr):
    return sorted({DIM[s] for s in sp.sympify(expr).free_symbols if s in DIM})


# ---------------------------------------------------------------------------------------------
def compare():
    out = assemble()
    PT = PI.PRINTED_TARGETS
    Fn4, p4 = out['Fn4'], out['p4']
    same = lambda e1, e2: sp.simplify(explicit(e1, Fn4, p4) - explicit(e2, Fn4, p4)) == 0
    print('== general D (units kappa~^2 k H^2) ==')
    print('   c2, c5, c6               :', out['c'])
    print("   nonlocal coef of (aa')^(D/2-1) a^2  Lap F :", out['nonlocal_a2_coef'])
    print("   nonlocal coef of (aa')^(D/2-1) a'^2 Lap F :", out['nonlocal_ap2_coef'])
    print('   local coef of i a^2 delta^D              :', out['local_coef'],
          ' -> D=4:', out['local_coef'].subs(D, 4))
    print('   k(D=4) =', out['k4'], '   F(D=4) =', out['Fn4'], '* y^', out['p4'])
    print('== D = 4, term by term (units kappa~^2 k; local in units i kappa~^2 k) ==')
    for t in ('109', '110', '111'):
        dn, dl = out['terms_D4'][t]
        pn = PT[t]['nonlocal_']
        print(f'   ({t}) derived nonlocal: {dn}   local: {dl}')
        print(f'         printed nonlocal: {pn}   local: {PT[t]["local"]}')
        print(f'         mass dimensions of the terms: derived {dims(dn)}  printed {dims(pn)}')
        print(f'         nonlocal equal (exact, explicit a, a\', y): {same(dn, pn)}')
    print('   G form of the derived (110), (111):', out['terms_D4_Gform'])
    print('== D = 4 total ==')
    tn, tl = out['total_D4']
    print('   derived (112\'):  nonlocal', tn, '   local', tl, '[i kappa~^2 k]')
    print('   printed (112) :  nonlocal', PT['112']['nonlocal_'], '   local 0')
    print('   nonlocal equal:', same(tn, PT['112']['nonlocal_']))
    print('   derived total = sum of derived (109)-(111):',
          same(tn, sum(out['terms_D4'][t][0] for t in ('109', '110', '111'))))
    ex = explicit(tn, Fn4, p4)
    print("   derived nonlocal, explicit (units kappa~^2 k):", sp.factor(ex))
    # ----- diagnosis of the printed (112) -----
    print('== how the printed (112) arises from the printed (109)-(111) ==')
    # drop the third terms of (110), (111); then (a d_0 + a' d'_0) F by (74) at D = 4
    c74a, c74b, c74c = [c.subs(D, 4) for c in PI.INPUTS['c74']['expr']]
    #   2H^3 (aa')^2 (a d_0 + a' d'_0)F = 2H^4 (aa')^2[(a+a')^2 yF' c74a + c74b aa' F] + 2 c74c H^2 (aa')^2 Lap I[F]
    via74 = 2 * (c74a * (G2y + 2 * G1y) + c74b * G1) + 2 * c74c * E1I
    recon = -4 * E2 + 12 * (4 * G1 + via74)
    print('   (109) + 12[4 G1 + 2 H^3 (aa\')^2 (a d_0 + a\' d\'_0)F via (74)] =', sp.expand(recon))
    print('   identical (as expressions) to printed (112):', sp.expand(recon - PT['112']['nonlocal_']) == 0)
    print('   and (74) itself holds for the a-placement printed in (110)-(111):',
          same(T5b + T6b, c74a * (G2y + 2 * G1y) + c74b * G1 + c74c * E1I))
    full_pr = PT['109']['nonlocal_'] + PT['110']['nonlocal_'] + PT['111']['nonlocal_']
    print('   printed (112) = printed (109)+(110)+(111) incl. third terms:', same(full_pr, PT['112']['nonlocal_']))
    # ----- Table II -----
    print('== Table II (coefficient of kappa~^2 H^4/(4pi)^4; functions of x = y/4) ==')
    print('   derived (y-calculus):', out['TableII'])
    print('   derived (x-calculus):', out['TableII_x'])
    print('   printed             :', PT['TableII']['rows'])
    t112y = to_table(PT['112']['nonlocal_'], out['k4'], Fn4, p4, 'y')
    t112x = to_table(PT['112']['nonlocal_'], out['k4'], Fn4, p4, 'x')
    print('   printed (112) -> table, consistent y-calculus:', t112y)
    print('   printed (112) -> table, d/dx, int dx, y kept :', t112x)
    eqrows = lambda A, B: all(sp.simplify(sp.sympify(A[r]) - sp.sympify(B[r])) == 0 for r in ROWS)
    print('   printed Table II == printed (112) in x-calculus (row by row):', eqrows(t112x, PT['TableII']['rows']))
    print('   printed Table II == printed (112) in y-calculus (row by row):', eqrows(t112y, PT['TableII']['rows']))
    print('   explicit: derived Table II == derived total     :',
          sp.simplify(table_explicit(out['TableII'], Fn4) - ex) == 0)
    print('   explicit: printed Table II == derived total     :',
          sp.simplify(table_explicit(PT['TableII']['rows'], Fn4) - ex) == 0)
    print('   explicit: printed Table II == printed (112)     :',
          sp.simplify(table_explicit(PT['TableII']['rows'], Fn4) - explicit(PT['112']['nonlocal_'], Fn4, p4)) == 0)
    print('   local term missing from (112)/Table II: ', tl, '[i kappa~^2 k] =',
          sp.simplify(tl.coeff(LH2a2) * out['k4'] / H**2), "* i kappa~^2 H^4 a^2 delta^4")
    return out


# ---------------------------------------------------------------------------------------------
kappa = sp.Symbol('kappa', positive=True)
CORRECTED_INPUTS = {
    # ledger T18-1: the kinetic vertex carries kappa, so (B.104) is proportional to kappa kappa~
    'pref104': kappa * kt,
}
KT_OF_KAPPA = {kt: (D - 2) * kappa / (8 * (D - 1))}     # kappa~ of (B.19)


def corrected_outputs():
    """Final corrected T19 results (sequential pass), built from assemble(CORRECTED_INPUTS).
    Frame: rescaled kernel M~^2 of phi~ (T01-2c); definition sign of (B.13)."""
    out = assemble(CORRECTED_INPUTS)
    pref = out['inputs']['pref104']
    k = out['inputs']['k45']
    w = sp.factor(sp.simplify(pref.subs(KT_OF_KAPPA) / kappa**2))          # (D-2)/(8(D-1))
    nl = sp.factor(out['nonlocal_a2_coef'])                                  # 8/(D-3)
    loc = sp.factor(out['local_coef'])                                       # -8(D-1)/(D-3)
    loc_k2 = sp.factor(sp.simplify(w * loc))                                 # -(D-2)/(D-3)
    # T10 convention: -iM~^2 > i kappa^2 (k/H^2) d3 H^4 a^2 delta^D  =>  d3 = loc_k2
    d3 = loc_k2
    # Table II, coefficient of pref*H^4/(4pi)^4 (pref = kappa kappa~), and of kappa^2 H^4/(4pi)^4 at D=4
    T2 = out['TableII']
    T2_k2 = {r: sp.nsimplify(sp.sympify(val) * w.subs(D, 4)) for r, val in T2.items()}
    T2_kt2 = {r: sp.nsimplify(sp.sympify(val) * sp.Integer(12)) for r, val in T2.items()}
    return {
        'prefactor': pref, 'weight_rel_kappa2': w,
        'nonlocal_genD': f'kappa kappa~ k H^2 * ({nl}) (aa\')^(D/2-1)(a^2+a\'^2) Lap F',
        'nonlocal_coef': nl, 'local_coef': loc,
        'local_genD': f'i kappa kappa~ k H^2 * ({loc}) a^2 delta^D = i kappa^2 k H^2 * ({loc_k2}) a^2 delta^D',
        'local_kappa2_coef': loc_k2, 'd3_T10_units_k_over_H2': d3, 'd3_D4': d3.subs(D, 4),
        'local_D4_units_ikappa2_over_16pi2': sp.nsimplify(2 * loc_k2.subs(D, 4)),   # k = 2/(16 pi^2) H^2
        'TableII_unit_kappa_kappat': T2, 'TableII_unit_kappa2_D4': T2_k2,
        'TableII_unit_kappat2_D4_for_comparison_with_print': T2_kt2,
        'k': k,
    }


def seq_compare():
    co = corrected_outputs()
    print('== SEQUENTIAL PASS: corrected inputs (ledger T18-1: pref104 = kappa kappa~) ==')
    for kk in ('prefactor', 'weight_rel_kappa2', 'nonlocal_genD', 'local_genD', 'd3_T10_units_k_over_H2',
               'd3_D4', 'local_D4_units_ikappa2_over_16pi2', 'TableII_unit_kappa_kappat',
               'TableII_unit_kappa2_D4', 'TableII_unit_kappat2_D4_for_comparison_with_print'):
        print(f'   {kk}: {co[kk]}')
    # T18 corrected output (6): terms 5+6, log share: -iM~^2 > -i kappa kappa~ X delta, X/P = 8(D-1)/(D-3), P = k H^2 a^2
    X_T18 = 8 * (D - 1) / (D - 3)
    print('   T18 hidden-delta prediction (terms 5+6, log): X/P = 8(D-1)/(D-3); ours -local_coef =',
          sp.factor(-co['local_coef']), ' agree:', sp.simplify(-co['local_coef'] - X_T18) == 0)
    print('   T18 d3 prediction -(D-2)/(D-3); ours', co['d3_T10_units_k_over_H2'], ' agree:',
          sp.simplify(co['d3_T10_units_k_over_H2'] + (D - 2) / (D - 3)) == 0)
    # the printed numbers must be multiplied by kappa/kappa~ = 8(D-1)/(D-2) (T18-1); no pole here, so x12
    print('   conversion printed->true prefactor kappa/kappa~ at D=4:', (8 * (D - 1) / (D - 2)).subs(D, 4))
    return co


if __name__ == '__main__':
    compare()
    seq_compare()
