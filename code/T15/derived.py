"""derived.py -- T15 targets recomputed from an inputs dictionary (assemble) and compared
with the printed values (compare).

Purpose
    Recompute the k ln(aa') ("logarithm") part of terms 1-4 of Paper B (B.62) --
    targets (B.68)-(B.72) and Table I -- from the inputs of printed_inputs.INPUTS, so
    that corrected inputs can be propagated by calling assemble() again.

Derivation encoded here (see notes/chapters/T15.tex for the full derivation)
    G = i Delta_cf is a flat function of Delta x with  d_0 d'_0 G = sigma i delta^D - Lap G
    (sigma = 1).  L = ln(aa'), d_0 L = H a, d'_0 L = H a', d_0 d'_0 L = 0.  With
        V1 = d_i d'_i [L d_i d'_i G],  W = d_0 d'_0 [L d_0 d'_0 G],
        V3 = d_i d'_0 [L d_i d'_0 G],  V4 = d_0 d'_i [L d_0 d'_i G]
    one has exactly (general D, distributions):
        V1 = L Lap^2 G
        W  = sigma i { L [a^2 Box + (D-2) H a d_0 - Lap] + H^2 a^2 } delta^D - sigma i L Lap delta^D
             + L Lap^2 G - X
        V3 = -sigma i L Lap delta^D + L Lap^2 G + Z3,   V4 = -sigma i L Lap delta^D + L Lap^2 G + Z4
    with X = H (a' d_0 + a d'_0) Lap G,  Z3 = H a' d'_0 Lap G,  Z4 = H a d_0 Lap G.
    Local terms use the KERNEL convention: "L O delta" is the kernel L(eta,eta') O_x delta^D(x-x').
    The coincident-left (CL) convention 2 ln(a) O delta is also returned.
    -iM^2_log = kappa^2 k [s1 V1 + s2 W + s3 V3 + s4 V4]   (s from (62)).
    F-basis: G = (aa')^n F(y), n = D/2 - 1, and (73), (74) with general coefficients.

    assemble(inputs) keys (all optional; defaults from printed_inputs.INPUTS):
        's62'   (s1, s2, s3, s4)      'CA63'  value substituted for the symbol C_A
        'c73'   (c73a, c73b)          'c74'   (c74a, c74b, c74c)
        'F_power', 'F_norm', 'k45', 'delta60'
    returns a dict with the general-D coefficients, the D = 4 term-by-term basis
    expressions (comparable with (68)-(72)) and Table I (y-calculus and x-calculus).

Expected result (python3 derived.py)
    (68) confirmed; (69), (70), (71), (72) and Table I disagree with the derivation;
    printed (72) = printed (68)+...+(71); printed Table I = printed (72) evaluated with
    d/dx and int dx (x = y/4) while explicit factors of y are kept.

Runtime  ~2 s.
"""
import sympy as sp
import printed_inputs as PI

D, H, x, L = PI.D, PI.H, PI.x, PI.L
B1, B2, B3, B3y, B4, B4y, B5, B6, P3, Q3, P4, Q4 = PI.BASIS
LaBox, LHad0, LLap, LH2a2, H2a2, Had0 = PI.LOC
# general-D structure symbols
LQ, X, Z3, Z4 = sp.symbols('LQ X Z3 Z4')     # L Lap^2 G, H(a'd0+a d0')Lap G, H a' d0' Lap G, H a d0 Lap G
gF1, gF2, gF3 = sp.symbols('gF1 gF2 gF3')     # (aa')^n {H^2 aa' Lap F, Lap^2 I[F], H^2(a^2+a'^2) Lap F}


def default_inputs():
    d = {k: v['expr'] for k, v in PI.INPUTS.items() if not isinstance(v['expr'], str)}
    return d


def _val(e, inp):
    return sp.sympify(e).subs(sp.Symbol('C_A'), inp['CA63'])


def assemble(inputs=None):
    inp = default_inputs()
    if inputs:
        inp.update(inputs)
    s1, s2, s3, s4 = [_val(s, inp) for s in inp['s62']]
    sig = inp['delta60']
    c73a, c73b = inp['c73']
    c74a, c74b, c74c = inp['c74']
    p = inp['F_power']
    n = D / 2 - 1
    out = {'inputs': inp}

    # ---------------- general D, units kappa^2 k ----------------
    V1 = LQ
    W_nl, W_loc = LQ - X, sig * (LaBox + (D - 2) * LHad0 - LLap + H2a2) - sig * LLap
    V3_nl, V3_loc = LQ + Z3, -sig * LLap
    V4_nl, V4_loc = LQ + Z4, -sig * LLap
    # CL convention for W: sigma{2l[a^2Box+(D-2)Ha d0 - Lap] - 2 H a d0} - sigma 2l Lap
    W_loc_CL = sig * (LaBox + (D - 2) * LHad0 - LLap - 2 * Had0) - sig * LLap
    NL = sp.expand(s1 * V1 + s2 * W_nl + s3 * V3_nl + s4 * V4_nl)
    LOCk = sp.expand(s2 * W_loc + s3 * V3_loc + s4 * V4_loc)
    LOCcl = sp.expand(s2 * W_loc_CL + s3 * V3_loc + s4 * V4_loc)
    out['terms_generalD'] = {'T1': (s1 * V1, 0), 'T2': (s2 * W_nl, s2 * W_loc),
                             'T3': (s3 * V3_nl, s3 * V3_loc), 'T4': (s4 * V4_nl, s4 * V4_loc)}
    out['nonlocal_G'] = NL
    out['local_kernel'] = sp.collect(sp.simplify(LOCk), [LaBox, LHad0, LLap, H2a2])
    out['local_CL'] = sp.collect(sp.simplify(LOCcl), [LaBox, LHad0, LLap, Had0])
    # F-basis, general D:  X = (aa')^n[(2n+c73a) H^2 aa' Lap F + c73b Lap^2 I[F]]
    Xf = (2 * n + c73a) * gF1 + c73b * gF2
    # Y = Z3+Z4 = (aa')^n[c74a H^2(a+a')^2 Lap(yF') + c74b H^2 aa' Lap F + c74c Lap^2 I[F] + n H^2(a^2+a'^2) Lap F]
    #   with y F' = p F:  (a+a')^2 = (a^2+a'^2) + 2aa'
    Yf = (2 * c74a * p + c74b) * gF1 + c74c * gF2 + (c74a * p + n) * gF3
    cX, cZ3, cZ4 = NL.coeff(X), NL.coeff(Z3), NL.coeff(Z4)
    if sp.simplify(cZ3 - cZ4) == 0:
        NLF = sp.expand(NL.coeff(LQ) * LQ + cX * Xf + cZ3 * Yf)
        out['nonlocal_F_generalD'] = {'LQ': sp.factor(NLF.coeff(LQ)), 'H2aa_LapF': sp.factor(NLF.coeff(gF1)),
                                      'Lap2_IF': sp.factor(NLF.coeff(gF2)), 'H2a2pa2_LapF': sp.factor(NLF.coeff(gF3))}
    else:
        out['nonlocal_F_generalD'] = None

    # ---------------- D = 4 basis forms, term by term ----------------
    n4, p4 = 1, p.subs(D, 4) if hasattr(p, 'subs') else p
    sub4 = lambda e: sp.nsimplify(sp.sympify(e).subs(D, 4))
    rep = {LQ: L * B6,                                     # G = (aa') F at D = 4
           X: sub4(2 * n4 + c73a) * B3 + sub4(c73b) * B5,
           Z3: n4 * P3 + Q3, Z4: n4 * P4 + Q4}
    T = {}
    for kk, (nl, lc) in out['terms_generalD'].items():
        T[kk] = (sp.expand(sub4(sp.sympify(nl).subs(rep))), sp.expand(sub4(lc)))
    out['terms_D4'] = T
    tot_nl = sp.expand(sum(v[0] for v in T.values()))
    tot_loc = sp.expand(sum(v[1] for v in T.values()))
    out['total_D4_basis'] = (reduce_Q(tot_nl, inp), tot_loc)
    out['total_D4_powerlaw'] = sp.expand(powerlaw(out['total_D4_basis'][0], p4))
    out['local_D4_kernel'] = sp.expand(sub4(out['local_kernel']))
    out['local_D4_CL'] = sp.expand(sub4(out['local_CL']))
    out['TableI_y'] = table_from_basis(out['total_D4_powerlaw'], 'y', inp)
    out['TableI_x'] = table_from_basis(out['total_D4_powerlaw'], 'x', inp)
    return out


def reduce_Q(e, inp=None):
    """Replace c(P3+P4) and c(Q3+Q4) by basis forms, using (74) at D = 4 (needs equal coefficients)."""
    inp = inp or default_inputs()
    c74a, c74b, c74c = [sp.sympify(c).subs(D, 4) for c in inp['c74']]
    e = sp.expand(e)
    out = e
    for (A, Bq) in ((P3, P4), (Q3, Q4)):
        cA, cB = e.coeff(A), e.coeff(Bq)
        if sp.simplify(cA - cB) != 0:
            raise ValueError('asymmetric P/Q coefficients')
    cP, cQ = e.coeff(P3), e.coeff(Q3)
    out = out - cP * (P3 + P4) - cQ * (Q3 + Q4)
    out += cP * B4                                                   # H^2 aa'(a^2+a'^2) Lap F
    # Q3+Q4 = H(aa')(a d0 + a' d0') Lap F = (aa') Lap [c74a H^2 (a+a')^2 yF' + c74b H^2 aa' F + c74c Lap I[F]]
    out += cQ * (c74a * (B4y + 2 * B3y) + c74b * B3 + c74c * B5)
    return sp.expand(out)


def powerlaw(e, p):
    """Use y F' = p F (F a pure power of y)."""
    return sp.expand(sp.sympify(e).subs({B3y: p * B3, B4y: p * B4}))


def table_from_basis(e, calculus, inp=None):
    """Table I rows (coefficient of kappa^2 H^4/(4pi)^4, functions of x = y/4) from a D = 4
    basis expression in units kappa^2 k.  calculus='y': derivatives/integrals in y (as defined
    in (84)); calculus='x': d/dx and int dx while explicit factors y are kept."""
    inp = inp or default_inputs()
    k4 = sp.simplify(inp['k45'].subs(D, 4))
    Fn = sp.simplify(inp['F_norm'].subs(D, 4))          # F = Fn / y = Fn/(4x)
    U = H**4 / (4 * sp.pi)**4
    F = Fn / (4 * x)
    if calculus == 'y':
        IF = Fn * sp.log(x)               # int dy Fn/y = Fn ln y = Fn ln x + const
        yFp = -Fn / (4 * x)               # y dF/dy
    else:
        IF = Fn / 4 * sp.log(x)           # int dx F
        yFp = 4 * x * sp.diff(F, x)       # y dF/dx with y = 4x
    e = sp.expand(e)
    fac = lambda c: sp.simplify(k4 * c / U)
    rows = {'(aa\')^3 H^4': fac(e.coeff(B1) * F),
            '(aa\')^2 H^2 Lap': fac(e.coeff(B2) * IF + e.coeff(B3) * F + e.coeff(B3y) * yFp),
            '(aa\')(a^2+a\'^2) H^2 Lap': fac(e.coeff(B4) * F + e.coeff(B4y) * yFp),
            '(aa\') Lap^2': fac(e.coeff(B5) * IF + e.coeff(B6) * F)}
    return {kk: sp.expand(v) for kk, v in rows.items()}


def compare(out=None):
    out = out or assemble()
    T = PI.PRINTED_TARGETS
    res = []
    print('== general D (units kappa^2 k; local in units i kappa^2 k, kernel convention) ==')
    NLG = out['nonlocal_G']
    print('  nonlocal, G form   :', {str(s): sp.factor(NLG.coeff(s)) for s in (LQ, X, Z3, Z4)},
          '  [LQ = L Lap^2 G, X = H(a\'d0+a d0\')Lap G, Z3 = H a\' d0\' Lap G, Z4 = H a d0 Lap G; Z3+Z4 = -X]')
    print('  nonlocal, F basis  :', out['nonlocal_F_generalD'])
    print('  local (kernel)     :', out['local_kernel'])
    print('  local (CL)         :', out['local_CL'])
    print('== D = 4, term by term: derived vs printed ==')
    for kk, num in (('T1', '68'), ('T2', '69'), ('T3', '70'), ('T4', '71')):
        dn, dl = out['terms_D4'][kk]
        pn, pl = T[num]['nonlocal_'], T[num]['local']
        okn = sp.simplify(dn - pn) == 0
        okl = sp.simplify(dl - pl) == 0
        print(f'  ({num}) nonlocal derived: {dn}\n        printed: {pn}   agree: {okn}')
        print(f'        local   derived: {dl}\n        printed: {pl}   agree: {okl}')
        res.append((num, okn, okl))
    dn, dl = out['total_D4_basis']
    pn, pl = T['72']['nonlocal_'], T['72']['local']
    print('  (72) nonlocal derived (basis):', dn)
    print('       nonlocal derived (y F\' = -F):', out['total_D4_powerlaw'])
    print('       printed:', pn, '  agree:', sp.simplify(powerlaw(dn - pn, -1)) == 0)
    print('       local derived:', dl, '| printed:', pl, '  agree:', sp.simplify(dl - pl) == 0)
    print('== bookkeeping on printed values ==')
    s = reduce_Q(sum(T[n]['nonlocal_'] for n in ('68', '69', '70', '71')))
    print('  printed (68)+(69)+(70)+(71) nonlocal == printed (72):', sp.simplify(s - pn) == 0)
    sl = sum(T[n]['local'] for n in ('68', '69', '70', '71'))
    print('  printed local sum == printed (72) local:', sp.simplify(sl - pl) == 0)
    ty, tx = table_from_basis(pn, 'y'), table_from_basis(pn, 'x')
    TI = T['TableI']['rows']
    print('  printed Table I == printed (72) with y-calculus:', all(sp.simplify(ty[r] - TI[r]) == 0 for r in TI))
    print('  printed Table I == printed (72) with x-calculus:', all(sp.simplify(tx[r] - TI[r]) == 0 for r in TI))
    print('  printed (72) evaluated with y-calculus (correct reading of (84)):')
    for r in TI:
        print(f'      {r:28s} {ty[r]}')
    print('== Table I: derived (y-calculus) vs printed ==')
    for r in TI:
        print(f'  {r:28s} derived: {str(out["TableI_y"][r]):14s} printed: {TI[r]}')
    print('  derived with x-calculus (for reference):', out['TableI_x'])
    F75 = sp.simplify(PI.INPUTS['F58']['expr'].subs(D, 4).subs(PI.y, 4 * x))
    print('== (75): F at D = 4 with y = 4x:', F75, ' printed:', T['75']['expr'],
          ' agree:', sp.simplify(F75 - T['75']['expr']) == 0)
    return res


# ---------------------------------------------------------------------------
# Sequential pass.  No ledger entry (T01-T14) changes a T15 input VALUE:
#   T02-2 (i Delta_cf = (aa')^(D/2-1) F, read as a flat G)  -- already the reading used here;
#   T02-4 (i Delta_A = A(y) + k ln(aa'))                    -- the input of this task;
#   T14-5 (index reading of term 1)                         -- irrelevant, L is spatially constant;
#   T14 (2) confirms the coefficients of terms 1-4 of (B.62).
# Hence CORRECTED_INPUTS = printed INPUTS and assemble(CORRECTED_INPUTS) = assemble().
CORRECTED_INPUTS = default_inputs()


def corrected_outputs():
    """Final corrected T15 results for later tasks (units as stated)."""
    out = assemble(CORRECTED_INPUTS)
    return {
        'nonlocal_generalD_units_kappa2_k': out['nonlocal_F_generalD'],   # LQ = ln(aa') zeta F,
        #   H2aa_LapF = (aa')^(D/2) H^2 Lap F = eps1 F, Lap2_IF = (aa')^(D/2-1) Lap^2 I[F] = zeta I[F]
        'local_generalD_units_i_kappa2_k_kernel': out['local_kernel'],
        'local_generalD_units_i_kappa2_k_CL': out['local_CL'],
        'nonlocal_D4_units_kappa2_k': out['total_D4_powerlaw'],           # 2 B3 - B5
        'local_D4_units_i_kappa2_k_kernel': out['local_D4_kernel'],
        'TableI_corrected_units_kappa2H4_over_(4pi)^4': out['TableI_y'],
        'kinetic_ln_total_with_T13_D4': 0,   # see check_kinetic_log_total.py
    }


if __name__ == '__main__':
    compare()
    print('== corrected_outputs() (sequential pass; corrected inputs = printed inputs) ==')
    for kk, v in corrected_outputs().items():
        print(f'  {kk}: {v}')
