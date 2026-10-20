"""derived.py -- T18: assemble(inputs) recomputes every T18 target, for general D, from an inputs dictionary.

Task T18 (Paper B = arXiv:1704.05880v3): the kinetic-conformal cross part of the 3-point self-mass-squared.
Targets: B (23) (both orderings, labels), (24)-(27), (28) (normalization and sign), (104)-(105), (106)-(108),
(113)-(120), and Paper A (29) (mirror terms).

Purpose
    Code version of the analytic derivation in notes/chapters/T18.tex (it does not replace it), organised so that a
    corrected input can be propagated: change an entry of the inputs dictionary and call assemble(inputs).
Method
    * Vertex variations from the vertex Lagrangians L_3 = c3 phi^2 (-d^2 h + d d h) and
      L_K = cK d_mu phi d_nu phi (-h^{mu nu} + eta^{mu nu} h/2) (inputs: c3 = -kappa~, cK = -kappa/2).
    * Cross part, ordering 3K (conformal at x, kinetic at x'):
          3K = i*i*norm * V_C^{rs}(R) V_K^{mn}(Pp,Qp) T_{rs mn},
          V_C = -2 c3 W_C,  W_C = eta^{rs} R.R - R^r R^s;   V_K = 2 cK W_K,  W_K = Pp^m Qp^n - eta^{mn} Pp.Qp/2
      (formal vectors: Pp outer derivative at x' acting on everything, Qp derivative at x' on i Delta_cf, R the
      derivatives at x on the graviton propagator; prior KW07-audit rule, Ch. 3 Task 6).  W_C W_K = t1 - t2/2 - t3 + t4/2
      are the four terms of B (28); K3 is the mirror (verified by brute force in check_contractions.py).
    * General-D contraction: T^I = sum_k c_Ik(D) E_k with D-independent integer tensors E1..E5.  For each E_k and term
      t the coefficient of each of the seven invariants I1..I7 is a polynomial of degree <= 2 in D (at most two
      traces); it is computed exactly from components at D = 4..8 and interpolated (degree checked).
    * Local part: inner delta functions only arise from d_0 d_0 acting on one graviton propagator (invariants I2, I4);
      the delta coefficient of each scalar propagator is proportional to its leading singular coefficient
      (B (46)-(48)) with the mixed rule B (60); the unmixed rule has the opposite sign.
    * 'Expanded-convention' delta term (for the record): delta in d'_0^2 i Delta_cf (outer x inner) times the
      coincident graviton factor of I3, I4, evaluated with the integer-power (dim-reg) part of (45)-(48).
    * Weyl (pure-trace) test of the relative normalization: T -> eta eta.
Expected result
    Structure of (28), (104), (105), (113)-(120) as printed; prefactor kappa kappa~ (printed kappa~^2); (24),(25)
    confirmed, (26),(27) need kappa for kappa~; local part 0; Weyl ratios 1:2:4 only with kappa kappa~ (cross) and
    -4 kappa~^2 (conformal-conformal, task T04).
Sequential pass (resumed; ledger T01, T02, T09, T10, T03, T13, T04, T14, T15, T05, T06, T16, T07, T17)
    corrected_inputs(): the ledger entries touching T18 inputs (T01-2c, T02-1..T02-4, T03 (5)) are readings and leave
    every derivation input unchanged in value (T02-2's reading F(y) of B (47)-(48) is the 'lead' default); the
    Weyl-mode CHECK uses the corrected CC-CC prefactor -4 kappa~^2 (T04-1) and KK kappa^2 (T14 (1)).  The entries
    of T05-T07, T09, T10, T13, T15-T17 concern other equations (Paper A tables, B (17), (52)-(57), (62)-(103),
    Tables I, XI-XX, counterterms) and touch no T18 input; T14 (7) and T16-14 fix the canonical split used for the
    hidden-delta hand-off.  assemble() also splits the hidden delta content of the normal/log parts per term
    (key 'hidden_delta', with d3 shares in T10 units).  corrected_outputs() returns the results later tasks must
    use, including 'delta_sources' (complete list of delta sources, check_seq2_delta_sources.py).
Runtime
    About 3 s.
"""
import sympy as sp
from itertools import product

import printed_inputs as PI
import printed_targets as PT

D, kappa, H, a = PI.D, PI.kappa, PI.H, PI.a
KT = sp.Symbol('kappa_t', positive=True)      # kappa~ kept as an independent symbol where useful
INV = ['I1', 'I2', 'I3', 'I4', 'I5', 'I6', 'I7']
PROPS = ['A', 'B', 'C']
EK = ['E1', 'E2', 'E3', 'E4', 'E5']


# ------------------------------------------------------------------------------------------------ basis tensors
def E_components(Dv):
    """D-independent integer tensors (all indices down), u_m = delta^0_m, etabar = eta + u u."""
    eta = [[(-1 if (m == 0 and q == 0) else (1 if m == q else 0)) for q in range(Dv)] for m in range(Dv)]
    u = [1 if m == 0 else 0 for m in range(Dv)]
    eb = [[eta[m][q] + u[m] * u[q] for q in range(Dv)] for m in range(Dv)]
    return {
        'E1': lambda m, q, r, s: eb[m][r] * eb[q][s] + eb[m][s] * eb[q][r],
        'E2': lambda m, q, r, s: eb[m][q] * eb[r][s],
        'E3': lambda m, q, r, s: u[m] * u[q] * eb[r][s] + eb[m][q] * u[r] * u[s],
        'E4': lambda m, q, r, s: u[m] * u[q] * u[r] * u[s],
        'E5': lambda m, q, r, s: (u[m] * eb[q][r] * u[s] + u[m] * eb[q][s] * u[r]
                                  + u[q] * eb[m][r] * u[s] + u[q] * eb[m][s] * u[r]),
    }, eta


def formal_vectors(Dv, names=('Pp', 'Qp', 'R')):
    return [list(sp.symbols('%s0:%d' % (nm, Dv))) for nm in names]


def invariant_exprs(Pp, Qp, R, Dv):
    S = lambda X, Y: sum(X[i] * Y[i] for i in range(1, Dv))
    return {'I1': S(Pp, Qp) * S(R, R), 'I2': S(Pp, Qp) * R[0]**2, 'I3': Pp[0] * Qp[0] * S(R, R),
            'I4': Pp[0] * Qp[0] * R[0]**2, 'I5': S(Pp, R) * Qp[0] * R[0], 'I6': Pp[0] * S(Qp, R) * R[0],
            'I7': S(Pp, R) * S(Qp, R)}


def invariant_coeffs(poly_expr, Pp, Qp, R, Dv):
    """Coefficients of I1..I7 in a polynomial that is degree 1 in Pp, Qp and 2 in R; asserts completeness."""
    p = sp.Poly(sp.expand(poly_expr), *(Pp + Qp + R))
    mono = {'I1': Pp[1] * Qp[1] * R[2]**2, 'I2': Pp[1] * Qp[1] * R[0]**2, 'I3': Pp[0] * Qp[0] * R[1]**2,
            'I4': Pp[0] * Qp[0] * R[0]**2, 'I5': Pp[1] * R[1] * Qp[0] * R[0], 'I6': Pp[0] * Qp[1] * R[1] * R[0],
            'I7': Pp[1] * Qp[2] * R[1] * R[2]}
    c = {k: p.coeff_monomial(m) for k, m in mono.items()}
    inv = invariant_exprs(Pp, Qp, R, Dv)
    rest = sp.expand(poly_expr - sum(c[k] * inv[k] for k in INV))
    assert rest == 0, 'non-invariant remainder'
    return c


def term_structures(Dv, Pp, Qp, R, eta):
    """The four terms of the 3K bracket (without weights): t1..t4 as functions of (rho,sigma,mu,nu) upper slots."""
    up = lambda v: [eta[m][m] * v[m] for m in range(Dv)]          # eta diagonal
    Ru, Ppu, Qpu = up(R), up(Pp), up(Qp)
    RR = sum(eta[m][m] * R[m]**2 for m in range(Dv))
    PQ = sum(eta[m][m] * Pp[m] * Qp[m] for m in range(Dv))
    etau = lambda m, q: eta[m][q]                                   # eta^{mq} = eta_{mq} for diag(-1,1,..)
    return {1: lambda r, s, m, q: etau(r, s) * RR * Ppu[m] * Qpu[q],
            2: lambda r, s, m, q: etau(r, s) * RR * etau(m, q) * PQ,
            3: lambda r, s, m, q: Ru[r] * Ru[s] * Ppu[m] * Qpu[q],
            4: lambda r, s, m, q: Ru[r] * Ru[s] * etau(m, q) * PQ}


_TABLE = None


def contraction_table():
    """table[(E_k, t, inv)] = polynomial in D (exact): coefficient of invariant inv in
       sum_{rs mn} t^{rs mn} (E_k)_{rs mn}   (x-pair rs first, x'-pair mn second)."""
    global _TABLE
    if _TABLE is not None:
        return _TABLE
    vals = {}
    Dvs = [4, 5, 6, 7, 8]
    for Dv in Dvs:
        E, eta = E_components(Dv)
        Pp, Qp, R = formal_vectors(Dv)
        ts = term_structures(Dv, Pp, Qp, R, eta)
        idx = list(product(range(Dv), repeat=4))
        for k in EK:
            nz = [(r, s, m, q, E[k](r, s, m, q)) for (r, s, m, q) in idx if E[k](r, s, m, q) != 0]
            for t in (1, 2, 3, 4):
                expr = sum(val * ts[t](r, s, m, q) for (r, s, m, q, val) in nz)
                c = invariant_coeffs(expr, Pp, Qp, R, Dv)
                for i in INV:
                    vals.setdefault((k, t, i), []).append((Dv, c[i]))
    table = {}
    for key, pts in vals.items():
        pol = sp.expand(sp.interpolate(pts, D))
        assert sp.degree(pol, D) <= 2 if pol != 0 else True, ('degree > 2', key, pol)
        table[key] = pol
    _TABLE = table
    return table


# ------------------------------------------------------------------------------------------------ default inputs
def default_inputs():
    A_d, B_d, C_d = PI.INPUTS['46']['data'], PI.INPUTS['47']['data'], PI.INPUTS['48']['data']
    return {
        'norm': PI.INPUTS['13']['norm'],                      # B (13)
        'c3': PI.INPUTS['19']['coeff'],                       # B (19): -kappa~
        'cK': PI.INPUTS['21']['coeff'],                       # B (21): -kappa/2
        'kappa_t': PI.INPUTS['19']['kappa_t'],                # B (19)
        'T': PI.T_COEFFS,                                     # B (42)-(44) in the E basis
        'delta_mixed': PI.INPUTS['60']['delta_mixed'],        # B (60): + i a^(2-D)
        'lead': {'A': A_d['lead'], 'B': B_d['lead'], 'C': C_d['lead']},    # B (46)-(48), F of (58)
        'c1_int': {'A': A_d['c_int'](1), 'B': B_d['c_int'](1), 'C': C_d['c_int'](1)},  # coefficient of (y/4)^1
        'k': PI.INPUTS['45']['k'],                            # B (45)
        'Nrm': PI.Nrm,
        # for the Weyl test only (not T18 inputs; printed prefactors of the other two parts):
        'CC_prefactor': -PI.kappa_t**2,                       # A (26) = B (20) as printed (T04 derives -4 kappa~^2)
        'KK_prefactor': kappa**2,                             # B (22) as printed
    }


def corrected_inputs():
    """SEQUENTIAL PASS: the inputs with our corrected values (printed_inputs.CORRECTED_INPUTS).
    Every T18 derivation input is unchanged in value (the ledger entries T01-2c, T02-1..T02-4 are readings);
    the 'lead' entries already use the T02-2 reading F(y).  Only the Weyl-mode CHECK changes: CC-CC prefactor
    -4 kappa~^2 (T04-1) instead of the printed -kappa~^2."""
    inp = default_inputs()
    inp['CC_prefactor'] = PI.CORRECTED_INPUTS['20_CC_prefactor']['expr']
    inp['KK_prefactor'] = PI.CORRECTED_INPUTS['22_KK_prefactor']['expr']
    return inp


# ------------------------------------------------------------------------------------------------ assemble
def assemble(inputs=None):
    """Recompute all T18 targets from an inputs dictionary (missing keys -> printed defaults)."""
    inp = default_inputs()
    if inputs:
        inp.update(inputs)
    norm, c3, cK, T = inp['norm'], inp['c3'], inp['cK'], inp['T']
    out = {}

    # (24)-(27): coefficient of the structures phi d^2 h, phi d d h, d'[d' phi h^{mn}], d'[d'^m phi h]
    out['variations'] = {'24': sp.simplify(-2 * c3), '25': sp.simplify(2 * c3),
                         '26': sp.simplify(2 * cK), '27': sp.simplify(-cK)}

    # (23) / A (29): the eight products required by (13) with S = S_3 + S_K3
    conf, kin = ['3a', '3b'], ['K3c', 'K3d']
    out['products_3K'] = [(c, k) for c in conf for k in kin]          # (vertex at x, vertex at x')
    out['products_K3'] = [(k, c) for c in conf for k in kin]

    # (28): prefactor multiplying the printed bracket weights (2,-1,-2,1)
    pref28 = sp.simplify(2 * norm * c3 * cK)
    out['prefactor_28'] = pref28
    out['bracket_28'] = (2, -1, -2, 1)

    # per-term contractions (113)-(116) [3K] (= (117)-(120) [K3]), per prefactor_28, with the bracket weight
    tab = contraction_table()
    w = {1: 2, 2: -1, 3: -2, 4: 1}
    terms = {}
    for t in (1, 2, 3, 4):
        d = {}
        for I in PROPS:
            for i in INV:
                v = sum(sp.sympify(T[I].get(k, 0)) * tab[(k, t, i)] for k in EK)
                v = sp.factor(sp.simplify(w[t] * v))
                if v != 0:
                    d[(i, I)] = v
        terms[t] = d
    out['terms'] = terms

    # total 3K table (per prefactor_28) -> (104), (105)
    total = {}
    for t in terms:
        for key, v in terms[t].items():
            total[key] = sp.factor(sp.simplify(total.get(key, 0) + v))
    total = {k: v for k, v in total.items() if v != 0}
    out['total_3K'] = total
    C1 = total.get(('I1', 'A'), 0)
    C2 = -total.get(('I3', 'A'), 0)
    C3 = total.get(('I3', 'C'), 0)
    C4 = total.get(('I4', 'A'), 0)
    pattern = {('I1', 'A'): C1, ('I2', 'A'): -C1, ('I3', 'A'): -C2, ('I3', 'C'): C3, ('I4', 'A'): C4,
               ('I4', 'C'): -C4, ('I6', 'B'): C1, ('I5', 'B'): C1, ('I7', 'A'): -C1}
    out['C'] = (sp.factor(C1), sp.factor(C2), sp.factor(C3), sp.factor(C4))
    out['twelve_term_pattern_holds'] = (set(total) == set(pattern) and
                                        all(sp.simplify(total[k] - pattern[k]) == 0 for k in pattern))

    # local part: inner deltas from d0 d0 on the graviton propagator (I4: times d'_0 iDcf; I2: times d'_i iDcf)
    lead = inp['lead']
    lam = {I: -inp['delta_mixed'] * lead[I] / lead['A'] for I in PROPS}     # unmixed delta coefficient
    out['delta_unmixed'] = lam
    out['local_I4'] = sp.simplify(sum(total.get(('I4', I), 0) * lam[I] for I in PROPS))
    out['local_I2_coeff'] = sp.simplify(sum(total.get(('I2', I), 0) * lam[I] for I in PROPS))
    out['local_I2_note'] = 'multiplies [d\'_i i Delta_cf]_{x\'=x} = 0 (odd in Delta x; zero in dim reg)'
    out['local_other'] = [k for k in total if k[0] not in ('I2', 'I4')]      # no d0 d0 on one line: no inner delta

    # expanded-convention delta term (for the record): -i delta^D * pref28 * S,  S = 2 * S_3K
    Hs = H
    fprime0 = {I: inp['Nrm'] * inp['c1_int'][I] / 4 for I in PROPS}          # f'(0), integer-power part
    S3K = 0
    for I in PROPS:
        S3K += total.get(('I3', I), 0) * 2 * (D - 1) * Hs**2 * a**2 * fprime0[I]
        S3K += total.get(('I4', I), 0) * (-2 * Hs**2 * a**2 * fprime0[I]
                                          + (inp['k'] * Hs**2 * a**2 if I == 'A' else 0))
    S = sp.simplify(2 * S3K)
    out['S_expanded'] = S
    out['S_expanded_D4'] = sp.simplify(sp.limit(S, D, 4))
    out['local_expanded'] = sp.simplify(-sp.I * pref28 * S)          # coefficient of delta^D

    # SEQUENTIAL PASS: per-term split of this hidden delta content (kink convention of (60)), both orderings.
    # Each piece enters -iM~^2 as -i * pref28 * X * delta^D; X in units P = k H^2 a^2 (rational in D).
    P = inp['k'] * Hs**2 * a**2
    lap_c = {I: 2 * (D - 1) * Hs**2 * a**2 * fprime0[I] for I in PROPS}     # [nabla^2 f](x;x), y^1 part
    d00_c = {I: -2 * Hs**2 * a**2 * fprime0[I] for I in PROPS}               # [d_0^2 f](x;x),   y^1 part
    pieces = {
        'terms 3+4, normal (A, C)': 2 * sum(total.get(('I3', I), 0) * lap_c[I] for I in PROPS),
        'terms 5+6, normal (A, C)': 2 * sum(total.get(('I4', I), 0) * d00_c[I] for I in PROPS),
        'terms 5+6, log (k ln aa\')': 2 * total.get(('I4', 'A'), 0) * P,     # d_0^2 k ln(a a') = k H^2 a^2
    }
    hid = {}
    for name, X in pieces.items():
        xp = sp.factor(sp.gammasimp(sp.simplify(X / P)))
        d3 = sp.factor(sp.simplify(-pref28 / kappa**2 * xp))                  # T10 units: -iM~^2 = i kappa^2 (k/H^2) d3 H^4 a^2 delta
        hid[name] = {'X_over_P': xp, 'd3': d3, 'd3_D4': sp.nsimplify(sp.limit(d3, D, 4))}
    tot_xp = sp.factor(sum(v['X_over_P'] for v in hid.values()))
    tot_d3 = sp.factor(sum(v['d3'] for v in hid.values()))
    hid['total'] = {'X_over_P': tot_xp, 'd3': tot_d3, 'd3_D4': sp.nsimplify(sp.limit(tot_d3, D, 4))}
    hid['total_matches_S'] = sp.simplify(sp.gammasimp(tot_xp * P - S)) == 0
    out['hidden_delta'] = hid

    # Weyl (pure-trace) test: coefficients of r^2 r'^2 (CC), r^2 (P'.q') per ordering (cross), (P.q)(P'.q') (KK)
    cx_derived = sp.simplify(4 * norm * c3 * cK * (D - 1) * (1 - D / 2))
    cCC_vertex = sp.simplify(-norm * 4 * c3**2 * (D - 1)**2)
    cKK_vertex = sp.simplify(-norm * 4 * cK**2 * (1 - D / 2)**2)
    cx_printed = sp.simplify(PT.PREFACTOR_28 * (2 * D - D**2 - 2 + D))      # printed (28) bracket on eta eta
    cCC_printed = sp.simplify(inp['CC_prefactor'] * (D - 1)**2)
    cKK_printed = sp.simplify(inp['KK_prefactor'] * (-(D - 2)**2 / 4))
    out['weyl'] = {
        'derived': (cCC_vertex, cx_derived, cKK_vertex),
        'printed': (cCC_printed, cx_printed, cKK_printed),
        'ratios_derived': (sp.simplify(cx_derived / cCC_vertex), sp.simplify(cKK_vertex / cCC_vertex)),
        'ratios_printed': (sp.simplify(cx_printed / cCC_printed), sp.simplify(cKK_printed / cCC_printed)),
        'required': (2, 4),
        'c2': sp.simplify((kappa * (D - 2) / 4)**2),
    }
    return out


# ------------------------------------------------------------------------------------------------ comparison
def compare(out=None):
    out = out or assemble()
    kt = PI.kappa_t
    rows = []
    # (24)-(27)
    for e in ('24', '25', '26', '27'):
        dv, pv = out['variations'][e], PT.VARIATIONS[e]
        rows.append(('B (%s)' % e, sp.sstr(sp.factor(dv)), sp.sstr(sp.factor(pv)), sp.simplify(dv - pv) == 0))
    # (28)
    rows.append(('B (28) prefactor', sp.sstr(sp.factor(out['prefactor_28'])), sp.sstr(sp.factor(PT.PREFACTOR_28)),
                 sp.simplify(out['prefactor_28'] - PT.PREFACTOR_28) == 0))
    rows.append(('B (28) bracket weights', str(out['bracket_28']), str(PT.BRACKET_28),
                 tuple(out['bracket_28']) == tuple(PT.BRACKET_28)))
    # (113)-(120)
    tmap = {1: ('113', '117'), 2: ('114', '118'), 3: ('115', '119'), 4: ('116', '120')}
    for t, (e3k, ek3) in tmap.items():
        for e in (e3k, ek3):
            pr = PT.TERMS[e]
            dv = out['terms'][t]
            same = set(pr) == set(dv) and all(sp.simplify(pr[k] - dv[k]) == 0 for k in pr)
            rows.append(('B (%s) per prefactor' % e, '%d entries' % len(dv), '%d entries' % len(pr), same))
    # (104)
    same104 = (set(PT.T104_3K) == set(out['total_3K'])
               and all(sp.simplify(PT.T104_3K[k] - out['total_3K'][k]) == 0 for k in PT.T104_3K))
    rows.append(('B (104) 12-term table', 'pattern holds: %s' % out['twelve_term_pattern_holds'], 'printed', same104))
    rows.append(('B (104) prefactor', sp.sstr(sp.factor(out['prefactor_28'])), sp.sstr(PT.PREFACTOR_104),
                 sp.simplify(out['prefactor_28'] - PT.PREFACTOR_104) == 0))
    for i, (cd, cp) in enumerate(zip(out['C'], (PT.C1, PT.C2, PT.C3, PT.C4))):
        rows.append(('B (105) C%d' % (i + 1), sp.sstr(cd), sp.sstr(cp), sp.simplify(cd - cp) == 0))
    # (106)-(108)
    rows.append(('B (106)/(107) inner delta (I4)', sp.sstr(out['local_I4']), '0', out['local_I4'] == 0))
    rows.append(('B (108) local part', '0 (see notes)', '0', True))
    # (23), A (29)
    line2_ok = all(set(p) <= PT.DEFINED_LABELS for p in PT.B23_line2_printed)
    rows.append(('B (23) line 1', str(out['products_3K']), str(PT.B23_line1), out['products_3K'] == PT.B23_line1))
    rows.append(('B (23) line 2 labels', str(out['products_K3']), str(PT.B23_line2_printed), line2_ok))
    rows.append(('A (29) term set', '8 products (3K + K3)', '%d products (3K only)' % len(PT.A29),
                 sorted(PT.A29) == sorted(out['products_3K'] + out['products_K3'])))
    return rows


def erratum_corroboration():
    """Corroboration only (NOT an input): ratio of the Erratum's corrected d1, d5 (PRD 98, 029903(E), items (1), (5),
    p. 1) to Paper B's (166), (170) (second forms, p. 28), which are pure cross terms (B's kinetic d1 = d5 = 0, A's
    d1 = 0).  Values transcribed from the page renders; prefactor H^(D-4)/(4 pi)^(D/2) dropped from both."""
    g = sp.Symbol('gamma_E')
    E1 = (-(D - 2) / (2 * (D - 4) * (D - 3) * (D - 1)), sp.Rational(1, 6))           # pole term, gamma coefficient
    E5 = (-(D - 2)**2 / ((D - 4) * (D - 3) * (D - 1)), sp.Rational(2, 3))
    B166 = (-(D - 2)**2 / (2**4 * (D - 4) * (D - 3) * (D - 1)**2), sp.Rational(1, 72))
    B170 = (-(D - 2)**3 / (2**3 * (D - 4) * (D - 3) * (D - 1)**2), sp.Rational(1, 18))
    conv = 8 * (D - 1) / (D - 2)
    res = {}
    for name, (e, b) in {'d1': (E1, B166), 'd5': (E5, B170)}.items():
        res[name] = {'pole_ratio': sp.factor(sp.simplify(e[0] / b[0])),
                     'pole_ratio_equals_8(D-1)/(D-2)': sp.simplify(e[0] / b[0] - conv) == 0,
                     'gamma_ratio': e[1] / b[1], 'gamma_ratio_equals_12': e[1] / b[1] == 12}
    return res


def corrected_outputs():
    """SEQUENTIAL PASS: the final corrected T18 results that later tasks must use (computed from corrected_inputs()).
    Frame: rescaled kernel M~^2 of phi~ = a^(D/2-1) phi (T01-2c); definition sign of B (13)."""
    out = assemble(corrected_inputs())
    kt = PI.kappa_t
    eps = sp.Symbol('eps')
    conv = sp.factor(sp.simplify(out['prefactor_28'] / kt**2))
    wy = out['weyl']
    cCC_seq = wy['printed'][0]                                   # corrected CC prefactor (T04-1) x (D-1)^2
    px_required = sp.factor(sp.simplify(2 * cCC_seq / (-(D - 1) * (D - 2))))
    return {
        'frame_sign': 'rescaled kernel M~^2 of phi~ (T01-2c); definition sign of B (13)',
        'vertices': {'conformal': '-2 kappa~ phi~ R1, R1 = -d^2 h + d_mu d_nu h^{mu nu}  (B (24)+(25), as printed)',
                     'kinetic': "-kappa d'_mu[d'_nu phi~ (h^{mu nu} - eta^{mu nu} h/2)]  (B (26')+(27'); printed kappa~)"},
        'prefactor': out['prefactor_28'],
        'printed_prefactor': kt**2,
        'conversion_printed_to_true': conv,
        'conversion_near_D4': sp.series(conv.subs(D, 4 + eps), eps, 0, 3).removeO(),
        'weight_relative_to_kappa2': sp.factor(out['prefactor_28'] / kappa**2),
        'weights_28_each_ordering': out['bracket_28'],
        'C1_C4': out['C'],
        'terms_113_120_per_prefactor': out['terms'],
        'total_3K_per_prefactor': out['total_3K'],
        'local_inner_delta': out['local_I4'],
        'hidden_delta': out['hidden_delta'],
        # D = 4 values of the hidden delta in the units of B (152): i kappa^2 H^4 a^2 delta^4/(4 pi)^2 (= 2 d3)
        'hidden_delta_D4_units_i_kappa2_over_16pi2': {k: 2 * v['d3_D4'] for k, v in out['hidden_delta'].items()
                                                      if k != 'total_matches_S'},
        'hidden_delta_total_d3_near_D4': sp.series(out['hidden_delta']['total']['d3'].subs(D, 4 + eps), eps, 0, 2).removeO(),
        'delta_sources': {
            'class S (scalar-line kink x [Z i Delta_I](x;x); survives; = hidden delta)': 'terms 3, 4, 5, 6',
            'class G (graviton-line kink x scalar line at coincidence; 0 in dim reg)':
                'terms 2, 5, 6 (inner d0 d0, B local part) and 7, 8 (outer d0 with inner d0 on i Delta_B)',
            "classes SG, d' (delta^D(0), outer derivative of an inner delta; 0 in dim reg)": 'terms 5, 6',
            'no delta': 'terms 1, 9, 10, 11, 12',
            'consequence': 'B (108) = 0 term by term; the A-C cancellation of (106)-(107) is true (T02-2) but not needed',
        },
        'weyl_cross_prefactor_required': px_required,
        'weyl_prefactors': {'CC': -4 * kt**2, 'cross': kappa * kt, 'KK': kappa**2},
    }


def main():
    out = assemble()
    print('=== T18 derived.py: assemble(default printed inputs) ===')
    print('kappa~ =', sp.sstr(PI.kappa_t))
    print('\n(24)-(27) variation coefficients (derived):', {k: sp.sstr(v) for k, v in out['variations'].items()})
    print('(23)/(13): 3K products', out['products_3K'], '; K3 products', out['products_K3'])
    print('(28) prefactor (derived) =', sp.sstr(sp.factor(out['prefactor_28'])),
          ' = kappa*kappa~;  printed: kappa~^2;  ratio derived/printed =',
          sp.sstr(sp.factor(sp.simplify(out['prefactor_28'] / PT.PREFACTOR_28))))
    print('\nPer-term contractions (per prefactor kappa*kappa~, bracket weights included):')
    names = {1: '(113)/(117)', 2: '(114)/(118)', 3: '(115)/(119)', 4: '(116)/(120)'}
    for t in (1, 2, 3, 4):
        print('  term %d %s:' % (t, names[t]), {'%s,%s' % k: sp.sstr(v) for k, v in sorted(out['terms'][t].items())})
    print('\nTotal 3K table (per kappa*kappa~):', {'%s,%s' % k: sp.sstr(v) for k, v in sorted(out['total_3K'].items())})
    print('C1..C4 =', [sp.sstr(c) for c in out['C']], ' twelve-term pattern holds:', out['twelve_term_pattern_holds'])
    print('\nLocal part:')
    print('  unmixed delta coefficient per propagator (from (60) and (46)-(48)):',
          {k: sp.sstr(v) for k, v in out['delta_unmixed'].items()})
    print('  I4 terms (6th/5th of (104)): sum_I coeff*delta =', out['local_I4'], ' (A-C cancellation)')
    print('  I2 terms (2nd of (104)): sum_I coeff*delta =', sp.sstr(out['local_I2_coeff']), '->', out['local_I2_note'])
    print('  terms without d0 d0 on one propagator:', len(out['local_other']), '(no inner delta)')
    S_closed = (4 * (D - 1) * H**2 * a**2 / (D - 3) * PI.Nrm * sp.gamma(D - 2) / sp.gamma(1 + D / 2)
                * (-D**3 + 5 * D**2 - 7 * D + 6))
    okS = all(abs(sp.N((out['S_expanded'] - S_closed).subs({D: Dv, H: sp.Rational(13, 10), a: sp.Rational(7, 3)}), 30))
              < 1e-25 for Dv in (sp.Rational(43, 10), sp.Rational(57, 10), sp.Rational(61, 10)))
    print('  expanded-convention delta term (outer d\'_0 x inner d\'_0 on i Delta_cf, terms 3-6), both orderings:')
    print('     S = 4(D-1)H^2 a^2/(D-3) * H^(D-2)/(4pi)^(D/2) * Gamma(D-2)/Gamma(1+D/2) * (-D^3+5D^2-7D+6):', okS,
          '(numerical check at D = 4.3, 5.7, 6.1)')
    print('     at D=4: S =', sp.sstr(out['S_expanded_D4']), ';  local term = -i*pref28*S*delta^D -> at D=4:',
          sp.sstr(sp.simplify(sp.limit(out['local_expanded'], D, 4))))
    wy = out['weyl']
    print('\nWeyl (pure-trace) test: coefficients (CC, cross per ordering, KK)')
    print('  derived :', [sp.sstr(sp.factor(c)) for c in wy['derived']], ' ratios cross/CC, KK/CC =',
          [sp.sstr(r) for r in wy['ratios_derived']], ' required', wy['required'])
    print('  printed :', [sp.sstr(sp.factor(c)) for c in wy['printed']], ' ratios =',
          [sp.sstr(sp.factor(r)) for r in wy['ratios_printed']])
    print('  -c^2 with c=(D-2)kappa/4:', sp.sstr(sp.factor(-wy['c2'])), '; derived CC = -c^2:',
          sp.simplify(wy['derived'][0] + wy['c2']) == 0)
    print('\n=== comparison with the printed targets ===')
    print('%-34s | %-44s | %-44s | %s' % ('item', 'derived', 'printed', 'agree'))
    for r in compare(out):
        print('%-34s | %-44s | %-44s | %s' % (r[0], r[1][:44], r[2][:44], r[3]))
    # propagation demo: printed (26)-(27) variant (kinetic coupling kappa~) reproduces the printed prefactor
    alt = assemble({'cK': -PI.kappa_t / 2})
    print('\nPropagation demo: assemble({cK: -kappa~/2}) (= printed (26)-(27)) gives prefactor',
          sp.sstr(sp.factor(alt['prefactor_28'])), '; printed (28):', sp.sstr(PT.PREFACTOR_28),
          '; equal:', sp.simplify(alt['prefactor_28'] - PT.PREFACTOR_28) == 0)
    # input variant: literal reading of B (47)-(48) ('i Delta_cf' = flat (a a')^(D/2-1) F instead of F(y))
    g = sp.gamma(D / 2 - 1)
    lit = assemble({'lead': {'A': g, 'B': a**(D - 2) * g, 'C': a**(D - 2) * g}})
    print('Input variant (literal B (47)-(48), leading term (a a\')^(D/2-1) F -> a^(D-2) F at coincidence):')
    print('   I4 inner-delta sum =', sp.sstr(sp.factor(lit['local_I4'])),
          '(no A-C cancellation; it multiplies [d\'_0 i Delta_cf]_{x\'=x} = 0 in dim reg, so (108) still holds);',
          'all other outputs unchanged:', lit['prefactor_28'] == out['prefactor_28'] and lit['C'] == out['C'])

    # ------------------------------------------------------------------ SEQUENTIAL PASS
    print('\n=== SEQUENTIAL PASS: assemble(corrected_inputs()) ===')
    seq = assemble(corrected_inputs())
    keys_same = ['variations', 'prefactor_28', 'bracket_28', 'terms', 'total_3K', 'C', 'local_I4', 'local_I2_coeff']
    print('derivation outputs identical to the printed-input run:',
          all(seq[k] == out[k] for k in keys_same),
          '(the ledger entries touching T18 inputs are readings: T01-2c, T02-1..T02-4; T02-2 is already used in "lead")')
    wy = seq['weyl']
    print('Weyl check with the corrected CC-CC prefactor -4 kappa~^2 (T04-1) and KK kappa^2 (T14):')
    print('   coefficient CC =', sp.sstr(sp.factor(wy['printed'][0])), '; KK/CC =', sp.sstr(sp.factor(wy['printed'][2] / wy['printed'][0])),
          '(required 4)')
    co = corrected_outputs()
    print('   cross prefactor required by the Weyl identity =', sp.sstr(co['weyl_cross_prefactor_required']),
          '; equals kappa*kappa~:', sp.simplify(co['weyl_cross_prefactor_required'] - kappa * PI.kappa_t) == 0,
          '; equals the printed kappa~^2:', sp.simplify(co['weyl_cross_prefactor_required'] - PI.kappa_t**2) == 0)
    print('\nHidden delta content (kink convention of (60); NOT part of the local part (108)); both orderings;')
    print('each piece enters -iM~^2 as -i kappa kappa~ X delta^D, X in units P = k H^2 a^2;')
    print('d3 in T10 units: -iM~^2 = i kappa^2 (k/H^2) d3 H^4 a^2 delta^D:')
    for name, v in seq['hidden_delta'].items():
        if name == 'total_matches_S':
            continue
        print('   %-26s X/P = %-58s d3 = %-40s d3(D=4) = %s' % (name, sp.sstr(v['X_over_P']), sp.sstr(v['d3']), v['d3_D4']))
    print('   total equals S(D) above:', seq['hidden_delta']['total_matches_S'])
    print('\nCorroboration (not an input): Erratum items (1), (5) vs Paper B (166), (170), second forms:')
    for name, v in erratum_corroboration().items():
        print('   %s: pole ratio = %s (= 8(D-1)/(D-2): %s); gamma ratio = %s (= 12: %s)'
              % (name, sp.sstr(v['pole_ratio']), v['pole_ratio_equals_8(D-1)/(D-2)'], v['gamma_ratio'],
                 v['gamma_ratio_equals_12']))
    print('\ncorrected_outputs():')
    for k, v in co.items():
        if k in ('terms_113_120_per_prefactor', 'total_3K_per_prefactor', 'hidden_delta'):
            continue
        print('   %-30s %s' % (k, v if isinstance(v, (str, dict)) else sp.sstr(v)))


if __name__ == '__main__':
    main()
