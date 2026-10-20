"""derived.py -- T03: the conformal 4-point contribution of Paper A, recomputed from its inputs.

Purpose
    `assemble(inputs)` recomputes every T03 target from a dictionary of printed inputs
    (default: printed_inputs.as_dict()), so that a correction of any input found by
    another task can be propagated by changing one entry.  Running the script prints the
    derived targets and compares them with the printed ones (printed_targets.py).

Targets recomputed (Paper A = arXiv:1409.7753v2)
    (19)   prefactor of the worked example, in kappa^2 and kappa~^2 units
    (21)   prefactor, ten relative coefficients, derivative placement (same leg / one per leg)
    (52)-(54) and the analogous contractions of the other nine terms
    (55)-(57) same-leg coincidence limits, and the mixed (one-per-leg) limits
    (58)   first term, exact in D, and its D = 4 value
    (59)   the ten D = 4 values, the bracket sum, the prefactor, the final result,
           finiteness (no pole at D = 4), and the result in general D
    plus: (59) recomputed with the literal reading of the primes of (21) and with all
          derivatives on one leg.

Method (derivation chain, all from the inputs)
    1. Coincidence rules for y (33) and ln(aa') (47), (4): derived here by explicit
       differentiation in coordinates (1 time + 2 space directions; the result is
       identified with alpha*eta_ab + beta*u_a u_b).
    2. Dimensional-regularization rule: only the (y/4)^1 terms of A, B, C, Eqs. (48)-(50),
       and k ln(aa') survive two derivatives at coincidence (assumption/convention of dim
       reg, see the notes).  Hence
         S^I_ab = lim d_a d_b  i Delta_I ,   X^I_ab = lim d_a d'_b i Delta_I .
    3. Each quartic term of (15) gives, after the second phi-variation (factor 2, delta^D),
       <term> = T^I contracted with S^I (both derivatives on one h) or X^I (one on each h);
       the contraction is done symbolically in D with tensor_engine.
    4. -i M^2_4pt = i * 2 * LCC_prefactor * kappa^2 * delta^D * sum_i c_i <term_i>.

Units
    K := H^{D-2}/(4pi)^{D/2};  values W_i are in units of K H^2 a^2 = H^D a^2/(4pi)^{D/2};
    values V_i = W_i / k are in units of P = H^D a^2 Gamma(D-1)/((4pi)^{D/2} Gamma(D/2))
    (the unit of (55)-(58)).  At D = 4, K H^2 a^2 = H^4 a^2/(16 pi^2), the unit of (59).

Expected result
    All comparisons 'True' except the notational items listed under 'printed vs derived'
    (prefactor of (59) is printed with kappa~^2 instead of kappa^2; the literal primes of
    (21) give 18 instead of 6).  Final: -iM^2_4pt = 2 i kappa^2 (H^4 a^2/16 pi^2) delta^4,
    general D: -D(D^2-9D+16)/16 * Gamma(D-1)/Gamma(D/2) * i kappa^2 H^D a^2/(4pi)^{D/2} delta^D.
    See expected_output/derived.txt.

Sequential pass
    The corrections ledger (T01, T02, T09, T10) changes no T03 input value
    (printed_inputs.LEDGER_STATUS), so assemble(CORRECTED_INPUTS) = assemble(printed inputs);
    the main block runs assemble(printed_inputs.CORRECTED_INPUTS).  `corrected_outputs(res)`
    returns the results later tasks must use (frame and sign of the kernel, the general-D
    coefficient, the c3 / Delta c3 statements, the frame split of item T03-6).  The
    independent checks of the sequential pass are in seq_check.py.

Runtime
    about 25 s.
"""
import sympy as sp
import tensor_engine as te
import printed_inputs as PI

D = te.D
R = sp.Rational
TERMS_NAMES = ['1', '2', '3', '4', '5', '6', '7', '8', '9', '10']


# ============================================================ step 1: coincidence rules
def coincidence_rules(inputs):
    """lim d_a d_b f and lim d_a d'_b f for f = y and f = ln(a a'), in units of H^2 a^2,
    identified as alpha*eta_ab + beta*u_a u_b.  Returns dict name -> (alpha, beta)."""
    Hs = sp.Symbol('H', positive=True)
    t, x1, x2, tp, x1p, x2p = sp.symbols('t x1 x2 tp x1p x2p')
    X = (t, x1, x2)
    Xp = (tp, x1p, x2p)
    a = inputs['a_of'](t, Hs)
    ap = inputs['a_of'](tp, Hs)
    funcs = {'y': inputs['y_of'](X, Xp, Hs), 'log': sp.log(a * ap)}
    coinc = {tp: t, x1p: x1, x2p: x2}
    out = {}
    for nm, f in funcs.items():
        for kind in ('same', 'cross'):
            M = sp.zeros(3, 3)
            for i in range(3):
                for j in range(3):
                    second = X[j] if kind == 'same' else Xp[j]
                    M[i, j] = sp.simplify(sp.diff(f, X[i], second).subs(coinc) / (Hs**2 * a**2))
            alpha = M[1, 1]
            beta = sp.simplify(M[0, 0] + alpha)       # eta_00 = -1, u_0 u_0 = 1
            ok = (sp.simplify(M[2, 2] - alpha) == 0 and all(M[i, j] == 0 for i in range(3) for j in range(3) if i != j))
            if not ok:
                raise ValueError(f"coincidence limit of {nm} ({kind}) is not of the form alpha eta + beta u u: {M}")
            out[f'{nm}_{kind}'] = (sp.simplify(alpha), beta)
    return out


# ============================================================ step 2: S^I, X^I
def coincidence_tensors(inputs, rules):
    """S^I_ab (both derivatives on one leg) and X^I_ab (one on each leg), units K H^2 a^2."""
    c1 = {'A': inputs['cA1'], 'B': inputs['cB1'], 'C': inputs['cC1']}
    k = inputs['k']

    def make(I, kind):
        ay, by = rules[f'y_{kind}']
        al, bl = rules[f'log_{kind}']
        cy = c1[I] / 4                      # term c1 (y/4)
        def L(i, j):
            e = te.add(te.scale(cy * ay, te.eta(i, j)), te.scale(cy * by, te.mul(te.u(i), te.u(j))))
            if I == 'A':
                e = te.add(e, te.scale(k * al, te.eta(i, j)), te.scale(k * bl, te.mul(te.u(i), te.u(j))))
            return e
        return L
    S = {I: make(I, 'same') for I in 'ABC'}
    X = {I: make(I, 'cross') for I in 'ABC'}
    return S, X


# ============================================================ tensor factors (44)-(46)
def T_tensor(I, inputs, m, n, r, s):
    eb, u, mul, add, scale = te.etabar, te.u, te.mul, te.add, te.scale
    if I == 'A':
        return add(scale(inputs['TA_sym'], add(mul(eb(m, r), eb(s, n)), mul(eb(m, s), eb(r, n)))),
                   scale(inputs['TA_trace'], mul(eb(m, n), eb(r, s))))
    if I == 'B':   # TB_coef * delta^0_(m etabar_n)(r delta^0_s)
        return scale(inputs['TB_coef'] / 4, add(mul(u(m), eb(n, r), u(s)), mul(u(m), eb(n, s), u(r)),
                                                 mul(u(n), eb(m, r), u(s)), mul(u(n), eb(m, s), u(r))))
    if I == 'C':
        f1 = add(scale(inputs['TC_inner'], mul(u(m), u(n))), eb(m, n))
        f2 = add(scale(inputs['TC_inner'], mul(u(r), u(s))), eb(r, s))
        return scale(inputs['TC_pref'], mul(f1, f2))
    raise ValueError(I)


# ============================================================ step 3: one term
def leg_kind(term):
    _, (h1, d1), (h2, d2) = term[:3]
    nd = (len(d1), len(d2))
    if nd in ((2, 0), (0, 2)):
        return 'same'
    if nd == (1, 1):
        return 'cross'
    raise ValueError(f"term must carry exactly two derivatives: {term}")


def simp(e):
    return sp.factor(sp.simplify(sp.gammasimp(e)))


def term_value(term, inputs, S, X, force=None):
    """<term> = sum_I T^I . (S^I or X^I), units K H^2 a^2.  force in {None,'same','cross'}."""
    _, (h1, d1), (h2, d2) = term[:3]
    kind = force or leg_kind(term)
    dd = list(d1) + list(d2)
    tot = sp.Integer(0)
    parts = {}
    for I in 'ABC':
        T = T_tensor(I, inputs, h1[0], h1[1], h2[0], h2[1])
        L = (S if kind == 'same' else X)[I](dd[0], dd[1])
        v = te.scalar(te.mul(T, L))
        parts[I] = v
        tot += v
    return simp(tot), parts


# ============================================================ step 4: assemble
def assemble(inputs=None, terms=None, force=None, normalization='lagrangian', pref21=None):
    """Recompute the T03 targets from `inputs` (default: printed inputs).
    terms: list of (coef, leg1, leg2, ...) to evaluate (default: inputs['bracket']).
    force: None (placement as written), 'same' or 'cross' (all terms forced).
    normalization: 'lagrangian' -> coefs are those of the bracket of (15);
                   'eq21'       -> coefs are relative to the (21) prefactor `pref21`
                                   (times kappa~^2), e.g. the printed (21) terms."""
    if inputs is None:
        inputs = PI.as_dict()
    if terms is None:
        terms = inputs['bracket']
    rules = coincidence_rules(inputs)
    S, X = coincidence_tensors(inputs, rules)
    k = inputs['k']
    W, kinds, parts = [], [], []
    for t in terms:
        v, p = term_value(t, inputs, S, X, force)
        W.append(v)
        parts.append(p)
        kinds.append(force or leg_kind(t))
    c = [t[0] for t in terms]
    LCC = inputs['LCC_prefactor']
    V = [simp(wi / k) for wi in W]                                                    # units of P
    if normalization == 'lagrangian':
        pref21 = simp(2 * LCC * c[0] / inputs['kt_over_k']**2)                       # coef of kappa~^2 i delta^D
        rel = [sp.nsimplify(ci / c[0]) for ci in c]
    else:
        rel = list(c)
    Sigma = simp(sum(r * v for r, v in zip(rel, V)))                                  # (21) bracket, units of P
    total_P = simp(pref21 * inputs['kt_over_k']**2 * Sigma)                           # coef of i kappa^2 P delta^D
    total = total_P * k                                                               # coef of i kappa^2 K H^2 a^2 delta^D
    total_expanded = sp.series(total, D, 4, 2).removeO()
    res = dict(
        rules=rules, S=S, X=X, kinds=kinds, W=W, V=V, parts=parts,
        pref21_kt2=pref21, rel21=rel, Sigma=Sigma,
        total_P=total_P,                                       # times i kappa^2 P delta^D
        total_coef=total,                                      # times i kappa^2 H^D a^2/(4pi)^{D/2} delta^D
        total_D4=sp.simplify(total.subs(D, 4)),                # times i kappa^2 H^4 a^2/(16pi^2) delta^4
        values_D4=[sp.simplify(w.subs(D, 4)) for w in W],       # units H^4 a^2/(16 pi^2)
        bracket_D4=sp.simplify(sum(r * w.subs(D, 4) for r, w in zip(rel, W))),
        pref59_kappa2=sp.simplify((pref21 * inputs['kt_over_k']**2).subs(D, 4)),   # coef of kappa^2
        pref59_kt2=sp.simplify(pref21.subs(D, 4)),
        total_series=total_expanded,
        has_pole=not bool(sp.limit(total, D, 4).is_finite),
    )
    # first-term (19) prefactor: 2*LCC*c_1 (coef of kappa^2 i delta^D d d <h h>)
    res['pref19_kappa2'] = sp.factor(sp.simplify(2 * LCC * c[0]))
    res['pref19_kt2'] = sp.factor(sp.simplify(2 * LCC * c[0] / inputs['kt_over_k']**2))
    return res


def contractions(inputs=None):
    """The four tensor contractions that occur in the ten terms, symbolic in D (free indices i,j)."""
    if inputs is None:
        inputs = PI.as_dict()
    out = {}
    for I in 'ABC':
        out[('mixed', I)] = te.canon(T_tensor(I, inputs, 'i', 'n', 'j', 'n'))          # [^{i n} T_{j n}]
        out[('trace', I)] = te.scalar(T_tensor(I, inputs, 'm', 'n', 'm', 'n'))         # [^{mn} T_{mn}]
        out[('single', I)] = te.canon(T_tensor(I, inputs, 'i', 'j', 'a', 'a'))         # [^{ij} T^a_a]
        out[('double', I)] = te.scalar(T_tensor(I, inputs, 'a', 'a', 'b', 'b'))        # [^a_a T^b_b]
    return out


# ============================================================ sequential pass: corrected outputs
def corrected_outputs(res=None):
    """Machine-readable corrected outputs of T03 (sequential pass) for later tasks.

    No ledger entry changes a T03 input (printed_inputs.LEDGER_STATUS), so the corrected result is
    assemble(CORRECTED_INPUTS) = assemble(printed inputs).  All kernels are in the definition sign of
    T01 (4): -iM~^2_4pt = < i delta^2 S_4 / delta phi~(x) delta phi~(x') >_0, rescaled frame
    (phi~ = a^{D/2-1} phi, ledger T01-2c)."""
    if res is None:
        res = assemble(PI.CORRECTED_INPUTS)
    k = PI.k_47
    return {
        'frame': "rescaled-frame kernel M~^2 of phi~ = a^{D/2-1} phi; M^2_phys = (aa')^{D/2-1} M~^2 (T01-2c)",
        'definition_sign': "-iM~^2_4pt = < i delta^2 S_4/delta phi~ delta phi~' >_0 (T01 (4)); no free sign convention",
        # -iM~^2_4pt = coef_general_D * i kappa^2 H^D a^2/(4pi)^{D/2} delta^D(x-x')
        'coef_general_D': sp.factor(res['total_coef']),               # -D(D^2-9D+16)/16 Gamma(D-1)/Gamma(D/2)
        'coef_units_P': res['total_P'],                               # times i kappa^2 P delta^D, P = H^D a^2 Gamma(D-1)/((4pi)^{D/2} Gamma(D/2))
        'D4': res['total_D4'],                                        # 2: times i kappa^2 H^4 a^2/(16 pi^2) delta^4
        'series_about_D4': res['total_series'],                       # 2 + (3 - gamma)(D - 4)
        'has_pole': res['has_pole'],                                  # False: finite
        'structure': "pure S3 = H^4 a^2 delta^D (T10 notation); x<->x' symmetric; satisfies the T10 row test trivially",
        'split_D4': {"k ln(aa')": 4, 'dS-invariant (y/4)^1': -2},    # units i kappa^2 H^4 a^2/(16 pi^2) delta^4
        'physical_frame': "-iM^2_phys,4pt = coef_general_D * i kappa^2 H^D a^D/(4pi)^{D/2} delta^D -> 2 i kappa^2 (H^4/16 pi^2) a^4 delta^4",
        'equivalent_mass': "m^2_4pt = -kappa^2 H^4/(8 pi^2) (finite, removable)",
        'Delta_c3_removing': {'vertices added (T10, B, C)': -sp.Rational(2) / (16 * sp.pi**2),
                              'subtracted, A (128)-(129)': sp.Rational(2) / (16 * sp.pi**2)},
        'coincidence_tensors_units_P': {
            'S^I_ab = lim d_a d_b i Delta_I': 's_I eta_ab + delta_IA u_a u_b',
            'X^I_ab = lim d_a d\'_b i Delta_I': '-s_I eta_ab',
            's_I': {'A': (D - 1) / D, 'B': -1 / D, 'C': 2 / (D * (D - 2))}},
        'V_units_P': res['V'],                                        # ten values exact in D
        'placement': res['kinds'],                                    # same leg: 1,2,3,9,10; one per leg: 4-8
        'pref21_kappa_tilde2': res['pref21_kt2'],                     # 32(D-1)/(D-2)
        'rel21': res['rel21'],
        'Sigma21': res['Sigma'],                                      # -D(D-1)(D^2-9D+16)/(8(D-2))
        'eq59_prefactor': "i kappa^2/3 = 48 i kappa~^2 (printed i kappa~^2/3 is a typo, T03-5)",
        'frame_split_T03_6': {
            'statement': "A (59) + KW07's physical-frame MMC 4-point is NOT the full 4-point; use A (59) + the rescaled "
                         "kinetic 4-point from B (14)",
            "g'_I (u_m u_n <gfrak2^{mn}> = sum_I g'_I i Delta_I(x;x))": {'A': D * (D - 1) / 4, 'B': -(D - 1) / 2,
                                                                       'C': sp.Rational(-3, 2)},
            'Delta(-iM~^2) = conv[conf_phys] - conf_resc':
                "2 i kappa^2 delta^D H^2 a^2 [D(D-2)/8 sum_I g'_I i Delta_I(x;x) + D(D-1)(D-2) k/8]",
            'ln a term': D**2 * (D - 1) * (D - 2) / 8 * k,            # times i kappa^2 K H^2 a^2 ln a delta^D; 24 i kappa^2 (H^4a^2/16pi^2) ln a delta^4 at D=4
        },
    }


# ============================================================ main: print and compare
if __name__ == '__main__':
    import printed_targets as PT
    inp = PI.as_dict()
    print("== sequential pass: ledger status of the T03 inputs ==")
    for key, txt in PI.LEDGER_STATUS.items():
        print(f"   {key:9s}: {txt}")
    print("   CORRECTED_INPUTS has the same entries and values as the printed inputs:",
          PI.CORRECTED_INPUTS.keys() == inp.keys() and all(
              (PI.CORRECTED_INPUTS[kk] is inp[kk]) or (PI.CORRECTED_INPUTS[kk] == inp[kk]) for kk in inp),
          "-> assemble(CORRECTED_INPUTS) = assemble(printed inputs)")
    res = assemble(PI.CORRECTED_INPUTS)
    print("== step 1: coincidence rules (units H^2 a^2), form alpha*eta_ab + beta*u_a u_b ==")
    for kname, v in res['rules'].items():
        print(f"   lim {kname:10s}: alpha = {v[0]}, beta = {v[1]}")
    print("== step 2: coincidence tensors in units of P (compare (55)-(57)) ==")
    k = inp['k']
    for I, Pn in zip('ABC', (PT.P55, PT.P56, PT.P57)):
        Sd = te.canon(te.scale(1 / k, res['S'][I]('i', 'j')))
        Xd = te.canon(te.scale(1 / k, res['X'][I]('i', 'j')))
        print(f"   S^{I}/P = {Sd}")
        print(f"   X^{I}/P = {Xd}")
        print(f"   S^{I} == printed ({ {'A':55,'B':56,'C':57}[I] }):", te.equal(te.scale(1 / k, res['S'][I]('i', 'j')), Pn('i', 'j')))
        Sm = te.scale(1, res['S'][I]('i', 'j'))
        print(f"   S^{I}+X^{I} (units K H^2 a^2) =", te.canon(te.add(res['S'][I]('i', 'j'), res['X'][I]('i', 'j'))))
    print("== (52)-(54) and the other contractions ==")
    con = contractions(inp)
    for I, Pn in zip('ABC', (PT.P52, PT.P53, PT.P54)):
        print(f"   [^(i n) T^{I}_(j n)] = {con[('mixed', I)]}   == printed: {te.equal(T_tensor(I, inp, 'i', 'n', 'j', 'n'), Pn('i', 'j'))}")
    for I in 'ABC':
        print(f"   I={I}: trace [^mn T_mn] = {con[('trace', I)]};  single [^ij T^a_a] = {con[('single', I)]};  double = {con[('double', I)]}")
    print("== (19), (21): prefactors and relative coefficients ==")
    print("   (19) prefactor, kappa^2 units  :", res['pref19_kappa2'], "  printed:", PT.P19_KAPPA2,
          "  equal:", sp.simplify(res['pref19_kappa2'] - PT.P19_KAPPA2) == 0)
    print("   (19) prefactor, kappa~^2 units :", res['pref19_kt2'], "  printed:", PT.P19_KTILDE2,
          "  equal:", sp.simplify(res['pref19_kt2'] - PT.P19_KTILDE2) == 0)
    print("   (21) prefactor                 :", res['pref21_kt2'], "  printed:", PT.P21_PREF,
          "  equal:", sp.simplify(res['pref21_kt2'] - PT.P21_PREF) == 0)
    print("   (21) relative coefficients     :", res['rel21'])
    print("        printed                   :", [t[0] for t in PT.P21_TERMS],
          "  equal:", res['rel21'] == [t[0] for t in PT.P21_TERMS])
    print("   leg placement from (15)        :", res['kinds'])
    print("   printed (21) placement (literal primes):", [leg_kind(t) for t in PT.P21_TERMS])
    print("== the ten terms, exact in D (units of P), and at D = 4 (units H^4 a^2/16 pi^2) ==")
    for i, (v, w4) in enumerate(zip(res['V'], res['values_D4']), 1):
        print(f"   term {i:2d} [{res['kinds'][i-1]:5s}]: {v}    D=4: {w4}")
    print("   printed (59) values:", PT.P59_VALUES, "  equal:", [int(x) for x in res['values_D4']] == PT.P59_VALUES)
    print("   (58): term 1 == printed (58):", sp.simplify(res['V'][0] - PT.P58) == 0, "  D=4:", res['values_D4'][0], "printed", PT.P58_D4)
    print("== (59) ==")
    print("   bracket sum (units H^4 a^2/16pi^2):", res['bracket_D4'], "   printed sum:",
          sum(c * v for c, v in zip(PT.P59_COEFS, PT.P59_VALUES)))
    print("   prefactor of the bracket: kappa^2 *", res['pref59_kappa2'], " = kappa~^2 *", res['pref59_kt2'],
          "  (printed: kappa~^2 * 1/3)")
    print("   final: -iM^2_4pt = ", res['total_D4'], "* i kappa^2 H^4 a^2/(16 pi^2) delta^4    printed:", PT.P59_FINAL)
    print("   printed prefactor (kappa~^2/3) x printed bracket = kappa~^2 *", sp.Rational(1, 3) * 6,
          "= kappa^2 *", sp.Rational(1, 3) * 6 / 144, " (inconsistent with the printed final 2 kappa^2)")
    print("== general D ==")
    print("   (21) bracket Sigma(D), units of P :", res['Sigma'])
    print("   -iM^2_4pt = [", res['total_P'], "] * Gamma(D-1)/Gamma(D/2) * i kappa^2 H^D a^2/(4pi)^{D/2} delta^D")
    print("   rational factor equals -D(D^2-9D+16)/16:", sp.simplify(res['total_P'] + D * (D**2 - 9 * D + 16) / 16) == 0)
    print("   in kappa~^2 units: [", simp(res['total_P'] / inp['kt_over_k']**2), "] * kappa~^2 P")
    print("   expansion about D = 4:", res['total_series'])
    print("   pole at D = 4:", res['has_pole'])
    # split into dS-invariant part and ln(aa') part
    rules = res['rules']
    S0, X0 = coincidence_tensors(dict(inp, k=0), rules)
    Wds = [term_value(t, inp, S0, X0)[0] for t in inp['bracket']]
    tot_ds = sp.factor(sp.simplify(2 * inp['LCC_prefactor'] * sum(t[0] * w for t, w in zip(inp['bracket'], Wds))))
    print("   dS-invariant part only (k ln(aa') dropped): D=4 value", sp.simplify(tot_ds.subs(D, 4)),
          "; ln(aa') part:", sp.simplify((res['total_coef'] - tot_ds).subs(D, 4)), " (units i kappa^2 H^4a^2/16pi^2 delta^4)")
    print("== readings of the primes in (21) ==")
    lit = assemble(inp, terms=PT.P21_TERMS, normalization='eq21', pref21=PT.P21_PREF)
    allc = assemble(inp, force='cross')
    alls = assemble(inp, force='same')
    for nm, rr in (('placement of (15) [same leg unprimed]', res), ('literal primes of (21)', lit),
                   ('all one-per-leg (all primed)', allc), ('all on one leg (all unprimed)', alls)):
        print(f"   {nm:40s}: values {[int(x) for x in rr['values_D4']]}, bracket {rr['bracket_D4']}, "
              f"-iM^2 = {rr['total_D4']} i kappa^2 H^4a^2/16pi^2 delta^4")
    print("   placement of (15) reproduces the printed (59) values and final result:",
          [int(x) for x in res['values_D4']] == PT.P59_VALUES and res['total_D4'] == PT.P59_FINAL,
          "|  literal primes of (21) reproduce the printed (59) values:",
          [int(x) for x in lit['values_D4']] == PT.P59_VALUES)
    print("== sequential pass: corrected outputs for later tasks (corrected_outputs()) ==")
    co = corrected_outputs(res)
    for kk in ('frame', 'definition_sign', 'coef_general_D', 'D4', 'series_about_D4', 'has_pole', 'structure',
               'split_D4', 'physical_frame', 'equivalent_mass', 'Delta_c3_removing', 'eq59_prefactor'):
        print(f"   {kk:20s}: {co[kk]}")
    print("   frame_split_T03_6   :", co['frame_split_T03_6']['statement'])
    print("                         ln a term (x i kappa^2 K H^2 a^2 ln a delta^D):", sp.factor(co['frame_split_T03_6']['ln a term']),
          "-> D=4:", sp.simplify(co['frame_split_T03_6']['ln a term'].subs(D, 4)),
          "(K H^2 a^2 = H^4 a^2/16 pi^2 at D=4)")
