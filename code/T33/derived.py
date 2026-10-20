"""derived.py -- assemble(inputs): recompute every T33 target from an inputs dictionary.

SEQUENTIAL PASS (corrected inputs; usage: python3 derived.py corrected [N])
    assemble_corrected(inputs=corrected_inputs.default_inputs(), N, order, M, keep, reps)
        full-k source of every corrected representation (C Tables I' V5/V5b, II' R/canonical, III' canonical/R3/R2),
        all rows, coefficients of a^-m (ln a)^j k^n for m <= M (growing terms included);
    contact_test(total, flat, N, M)
        representation test against flat_rep.py: off-diagonal coefficients (m != n) equal to the flat ones, diagonal
        ln a = 2 x flat ell-coefficient, no growth; returns violations and the diagonal (contact) coefficients;
    corrected_outputs()
        machine-readable summary of the corrected T33 results for later tasks.
    Expected (expected_output/derived_corrected_N8.txt): every representation: non-falling part = its (54) constant
    (k-independent), no growth, 0 violations; pairing with the local d3 gives 2/3 (c3 = 0); u1 = S_tot ln a (f = 1),
    S_tot ln a/3 (f = 3).  Runtime N = 8: about 45 s.
The rest of this docstring describes the first-draft (printed-input) assembly, kept as the step check.

Purpose
    T33 = validity of the simplification (54) of Paper C (arXiv:1708.01831v3) for the conformally
    coupled (CC) mode, with the full k dependence.  assemble() recomputes, from the printed inputs of
    printed_inputs.py (or corrected variants of them):
      (1) the non-falling part of the right-hand side R(a,k) of (27), per row, per table and in total,
          order by order in k/H through k^NMAX (k^0 = the result under (54));
      (2) its decomposition into a ln a, a, ln^2 a, ln a, 1;
      (3) the exact-in-k leading coefficients from the structural formula derived in the notes,
              A_T(k) = -w_T P_T(2) F(k),
              B_T(k) =  w_T [ P_T(2) h(k) + (P_T'(2) - Q_T(2)) F(k) ],
          with P_T, Q_T the polynomials (in Box/H^2 -> lambda) of the ln x/x and 1/x coefficients of
          rows 5-8 of table T, and F, h the two universal functions
              F(k) = int_0^1 dv e^{ikv} sin(kv)/(kv),
              h(k) = sum_{n,m} (i^n/n!) ((-1)^m/(2m+1)!) k^(n+2m) [1/(p+1)^2 + 2 O_m/(p+1)],
                     p = n + 2m,  O_m = sum_{j=0}^m 1/(2j+1);
          and the check that they agree with the k-expansion of (1) at every order;
      (4) the non-falling particular solution u1 of (27) for the printed operator d_t^2 + 3H d_t and for
          the operator d_t^2 + H d_t derived from (26), order by order in k.
    Units: R in units of u0(0,k) H^4/(4 pi)^2; u1 in units of u0(0,k) H^2/(4 pi)^2; k means k/H;
    L = ln a.

Inputs dictionary (printed_inputs.default_inputs()):
    tables   {'I','II','III'}: list of rows (label, monomials, n_box, n_lap, coeffs, lnaa_coeffs)
    weights  {'I','II','III'}: kappa-weight relative to kappa^2 (function of D or number)
    D        dimension at which the weights are evaluated (4)
    friction {'printed': 3, 'derived': 1}: coefficient f of H d_t in the left-hand side of (27)
    tree_mode 'CC' (u0 = e^{-ik eta}/sqrt(2k), C (23))
    NMAX     maximal power of k
    a_init   fixed at 1 (C (20)); for another initial time use the dilatation rule of the notes,
             R(a, k; a_i) = R(a/a_i, k/a_i; 1) (exact except for the explicit ln(aa') pieces)

Usage
    python3 derived.py [N]     prints the targets (default N = 6)

Expected result (see expected_output/derived_N6.txt)
    total non-falling source:
        k^0: (1729/80 - L/40) a + (4349/80) L^2 - (2029/48) L - 769/48 - 749 pi^2/120
        k^1: i[(54/5 - L/80) a + (1949/40) L + 6961/240], ...
    structural formula == k-expansion for every table, every row 5-8 and every order (difference 0);
    a ln a and a terms only from rows 5-8; ln^2 a and pi^2 only at k^0 (checked row by row);
    u1 coefficients for both operators with vanishing non-falling residual (including k^2/a^2).

Runtime: N = 6: about 30 s.
"""
import sys
import sympy as sp
from kexp_cc import KExpansionCC, nonfalling_by_order, k
from engine_cc import La, a
import printed_inputs as PI

L = La
BASIS_SRC = [(1, 1), (1, 0), (0, 2), (0, 1), (0, 0)]          # a L, a, L^2, L, 1
NAMES_SRC = {(1, 1): 'a ln a', (1, 0): 'a', (0, 2): 'ln^2 a', (0, 1): 'ln a', (0, 0): '1'}


def weight_value(wexpr, D=4):
    return sp.simplify(sp.sympify(wexpr).subs(PI.D, D))


def decompose(expr, strict=False):
    """non-falling expression -> {(power of a, power of L): coefficient}.  Terms outside the printed-case
    basis {a L, a, L^2, L, 1} (e.g. a^2 for corrected inputs) are kept; strict=True raises instead."""
    e = sp.expand(expr)
    out = {}
    if e == 0:
        return out
    for term in sp.Add.make_args(e):
        c, rest = term.as_independent(a, La)
        pa = sp.degree(rest, a) if rest.has(a) else 0
        pL = sp.degree(rest, La) if rest.has(La) else 0
        if sp.simplify(rest - a**pa*La**pL) != 0:
            raise ValueError(f'unexpected term {term}')
        out[(pa, pL)] = sp.expand(out.get((pa, pL), 0) + c)
    for key in out:
        if strict and key not in BASIS_SRC:
            raise ValueError(f'non-falling term outside the basis: {key}: {out[key]}')
    return {kk: v for kk, v in out.items() if v != 0}


# ----------------------------------------------------------------------------- universal functions
def F_series(N):
    """F(k) = int_0^1 e^{ikv} sinc(kv) dv, coefficients of k^0..k^N (exact)"""
    c = {}
    for n in range(N + 1):
        for m in range(N//2 + 1):
            p = n + 2*m
            if p > N:
                continue
            c[p] = c.get(p, 0) + sp.I**n/sp.factorial(n)*sp.Integer(-1)**m/sp.factorial(2*m + 1)/(p + 1)
    return [sp.expand(c.get(p, 0)) for p in range(N + 1)]


def h_series(N):
    """h(k) (the 1/a coefficient of G_2[ln^2 x] - 2 ln a G_2[ln x]), coefficients of k^0..k^N (exact)"""
    c = {}
    for n in range(N + 1):
        for m in range(N//2 + 1):
            p = n + 2*m
            if p > N:
                continue
            Om = sum(sp.Rational(1, 2*j + 1) for j in range(m + 1))
            c[p] = c.get(p, 0) + (sp.I**n/sp.factorial(n)*sp.Integer(-1)**m/sp.factorial(2*m + 1)
                                  * (sp.Rational(1, (p + 1)**2) + 2*Om/(p + 1)))
    return [sp.expand(c.get(p, 0)) for p in range(N + 1)]


def F_exact(kk):
    """closed form: F(k) = Si(2k)/(2k) + i [gamma + ln(2k) - Ci(2k)]/(2k)  (mpmath)"""
    import mpmath as mp
    kk = mp.mpf(kk)
    return mp.si(2*kk)/(2*kk) + 1j*(mp.euler + mp.log(2*kk) - mp.ci(2*kk))/(2*kk)


def h_from_series(kk, N=80):
    """h(k) by summing its series to order N (mpmath, for moderate k)"""
    import mpmath as mp
    mp.mp.dps = 40
    kk = mp.mpf(kk)
    tot = mp.mpc(0)
    for n in range(N + 1):
        for m in range(N//2 + 1):
            p = n + 2*m
            if p > N:
                continue
            Om = mp.fsum(mp.mpf(1)/(2*j + 1) for j in range(m + 1))
            tot += (1j)**n/mp.factorial(n)*(-1)**m/mp.factorial(2*m + 1)*kk**p*(mp.mpf(1)/(p + 1)**2 + 2*Om/(p + 1))
    return tot


# ----------------------------------------------------------------------------- structural formula
def structural_coefficients(rows, wT):
    """P(2), P'(2), Q(2) from rows with monomials (4,2),(2,4) [rows 5-8]; returns dict"""
    lam = sp.Symbol('lambda')
    P = 0
    Q = 0
    for (lab, mono, nb, nl, cf, cl) in rows:
        if sorted(mono) != [(2, 4), (4, 2)] or nl != 0:
            continue
        P += cf.get('lnx/x', 0)*lam**nb
        Q += cf.get('1/x', 0)*lam**nb
        if cl or set(cf) - {'lnx/x', '1/x'}:
            return None      # structural formula derived only for ln x/x and 1/x in rows 5-8 (printed case)
    P2 = P.subs(lam, 2) if P != 0 else sp.Integer(0)
    dP2 = sp.diff(P, lam).subs(lam, 2) if P != 0 else sp.Integer(0)
    Q2 = Q.subs(lam, 2) if Q != 0 else sp.Integer(0)
    return {'P2': sp.expand(P2), 'dP2': sp.expand(dP2), 'Q2': sp.expand(Q2),
            'A_F': sp.expand(-wT*P2), 'B_h': sp.expand(wT*P2), 'B_F': sp.expand(wT*(dP2 - Q2))}


def row_structural(row, wT):
    """exact-in-k leading coefficients of one row of type (aa')^2(a^2+a'^2) Box^n:
       a ln a: -2^n c_ln F ;  a: c_ln 2^n h + (n 2^(n-1) c_ln - 2^n c_1) F   (times wT)"""
    lab, mono, nb, nl, cf, cl = row
    cln = cf.get('lnx/x', 0)
    c1 = cf.get('1/x', 0)
    n = nb
    return {'A_F': sp.expand(-wT*2**n*cln),
            'B_h': sp.expand(wT*cln*2**n),
            'B_F': sp.expand(wT*(n*sp.Rational(2**n, 2)*cln - 2**n*c1))}


# ----------------------------------------------------------------------------- particular solutions
def particular(src, f):
    """non-falling particular solution of (theta^2 + f theta) u = src  (theta = a d/da = d/(H dt)),
       src = {(i, j): c} for a^i L^j, i in {0, 1}, j <= 2 (a L^2 not needed).  Returns {(i, j): c}
       for u (the homogeneous constant is dropped).  Derivation: (theta^2 + f theta)(a^n Q(L))
       = a^n [ (n^2 + f n) Q + (2n + f) Q' + Q'' ]."""
    out = {}
    q = sp.symbols('q0:12')
    for n in sorted({i for (i, j) in src}):
        P = sum(c*L**j for (i, j), c in src.items() if i == n)
        if P == 0:
            continue
        deg = sp.degree(P, L) if P.has(L) else 0
        if n != 0:                    # n^2 + f n != 0: non-resonant
            Qp = sum(q[j]*L**j for j in range(deg + 1))
        else:                         # n = 0 is resonant with the constant homogeneous solution
            Qp = sum(q[j]*L**j for j in range(1, deg + 2))
        expr = sp.expand((n**2 + f*n)*Qp + (2*n + f)*sp.diff(Qp, L) + sp.diff(Qp, L, 2) - P)
        sol = sp.solve(sp.Poly(expr, L).coeffs(), [s for s in q if Qp.has(s)], dict=True)[0]
        Qs = sp.expand(Qp.subs(sol))
        for j in range(0, deg + 2):
            cj = Qs.coeff(L, j) if j > 0 else Qs.subs(L, 0)
            if cj != 0:
                out[(n, j)] = sp.expand(cj)
    return out


def residual_check(src, sol, f):
    """apply (theta^2 + f theta) + k^2/a^2 to the particular solution: the non-falling residual must be 0"""
    u = sum(c*a**i*L**j for (i, j), c in sol.items())
    th = lambda g: sp.expand(a*(sp.diff(g, a) + sp.diff(g, La)/a))
    lhs = sp.expand(th(th(u)) + f*th(u) + k**2*u/a**2)
    srcx = sum(c*a**i*L**j for (i, j), c in src.items())
    from engine_cc import truncate
    return sp.simplify(truncate(lhs - srcx, 0))


# ----------------------------------------------------------------------------- main assembly
def assemble(inputs=None, verbose=False):
    """Recompute all T33 targets from an inputs dictionary (see module docstring)."""
    if inputs is None:
        inputs = PI.default_inputs()
    N = inputs.get('NMAX', 6)
    E = KExpansionCC(N, tree_mode=inputs.get('tree_mode', 'CC'))
    out = {'rows': {}, 'tables': {}, 'total': {}, 'weights': {}, 'structural': {}, 'row_structural': {},
           'struct_check': {}, 'u1': {}, 'N': N}
    total = 0
    for T, rows in inputs['tables'].items():
        wT = weight_value(inputs['weights'][T], inputs.get('D', 4))
        out['weights'][T] = wT
        ttot = 0
        for i, row in enumerate(rows, 1):
            r = E.row_rhs(row, wT)
            ttot += r
            out['rows'][(T, i)] = {n: decompose(v) for n, v in nonfalling_by_order(r, N).items()}
            if verbose:
                print(f'  row {T}.{i} done', flush=True)
        out['tables'][T] = {n: decompose(v) for n, v in nonfalling_by_order(ttot, N).items()}
        out['structural'][T] = structural_coefficients(rows, wT)
        total += ttot
    out['total'] = {n: decompose(v) for n, v in nonfalling_by_order(total, N).items()}
    out['outside_basis'] = sorted({(key, n, kk) for key, orders in out['rows'].items()
                                   for n, dct in orders.items() for kk in dct if kk not in BASIS_SRC})
    # structural formula vs k-expansion
    Fs, hs = F_series(N), h_series(N)
    out['F_series'], out['h_series'] = Fs, hs
    chk = {}
    for T, rows in inputs['tables'].items():
        sc = out['structural'][T]
        if sc is None:          # e.g. corrected tables with other f-types: no structural cross-check
            continue
        for n in range(N + 1):
            A_pred = sc['A_F']*Fs[n]
            B_pred = sc['B_h']*hs[n] + sc['B_F']*Fs[n]
            got = out['tables'][T][n]
            chk[(T, n)] = (sp.simplify(got.get((1, 1), 0) - A_pred), sp.simplify(got.get((1, 0), 0) - B_pred))
        for i, row in enumerate(rows, 1):
            if sorted(row[1]) == [(2, 4), (4, 2)] and row[3] == 0:
                rs = row_structural(row, out['weights'][T])
                out['row_structural'][(T, i)] = rs
                for n in range(N + 1):
                    got = out['rows'][(T, i)][n]
                    chk[(T, i, n)] = (sp.simplify(got.get((1, 1), 0) - rs['A_F']*Fs[n]),
                                      sp.simplify(got.get((1, 0), 0) - rs['B_h']*hs[n] - rs['B_F']*Fs[n]))
            else:
                for n in range(N + 1):
                    got = out['rows'][(T, i)][n]
                    chk[(T, i, n)] = (got.get((1, 1), 0), got.get((1, 0), 0))   # must be (0, 0)
    out['struct_check'] = chk
    if all(out['structural'][T] is not None for T in inputs['tables']):
        out['A_tot_F'] = sp.expand(sum(out['structural'][T]['A_F'] for T in inputs['tables']))
        out['B_tot_h'] = sp.expand(sum(out['structural'][T]['B_h'] for T in inputs['tables']))
        out['B_tot_F'] = sp.expand(sum(out['structural'][T]['B_F'] for T in inputs['tables']))
    else:
        out['A_tot_F'] = out['B_tot_h'] = out['B_tot_F'] = None
    # u1 for the printed and the derived operator
    for name, f in inputs['friction'].items():
        out['u1'][name] = {}
        for n in range(N + 1):
            sol = particular(out['total'][n], f)
            res = residual_check(out['total'][n], sol, f)
            out['u1'][name][n] = (sol, res)
    return out


def fmt(dct, keys=BASIS_SRC, names=NAMES_SRC):
    parts = []
    for kk in keys:
        if kk in dct and dct[kk] != 0:
            parts.append(f'[{names[kk]}] {sp.expand(dct[kk])}')
    for kk in sorted(set(dct) - set(keys), reverse=True):      # terms outside the basis, if any
        if dct[kk] != 0:
            parts.append(f'[a^{kk[0]} ln^{kk[1]} a] {sp.expand(dct[kk])}')
    return ',  '.join(parts) if parts else '0'


U_KEYS = [(1, 1), (1, 0), (0, 3), (0, 2), (0, 1)]
U_NAMES = {(1, 1): 'a ln a', (1, 0): 'a', (0, 3): 'ln^3 a', (0, 2): 'ln^2 a', (0, 1): 'ln a'}


# =============================================================================================================
# SEQUENTIAL PASS: corrected inputs (corrected_inputs.py).  The functions above are kept for the printed inputs.
# =============================================================================================================
SECTOR = {'I': None, 'II': 'kinetic', 'III': 'cross'}


def coeff_table(expr, M=3):
    """{(m, j, n): c} = coefficient of a^(-m) (ln a)^j k^n of expr, for every m <= M (growing terms: m < 0)."""
    out = {}
    for term in sp.Add.make_args(sp.expand(expr)):
        if term == 0:
            continue
        c, rest = term.as_independent(a, La, k)
        pw = rest.as_powers_dict()
        ea, j, n = pw.get(a, 0), pw.get(La, 0), pw.get(k, 0)
        if sp.simplify(rest - a**ea*La**j*k**n) != 0:
            raise ValueError(f'unexpected term {term}')
        m = -int(ea)
        if m > M:
            continue
        key = (m, int(j), int(n))
        out[key] = out.get(key, 0) + c
    return {kk: sp.expand(v) for kk, v in out.items() if sp.simplify(v) != 0}   # no nsimplify: it mangles exact rationals


def assemble_corrected(inputs=None, N=6, order=3, M=3, keep=None, reps=None, verbose=False):
    """Source R(a,k) of (C.27') for every corrected table representation, all rows, full k dependence through k^N.
    Returns {(T, rep): {'labels', 'rows': [coeff_table], 'total': coeff_table}} (weights nu included;
    units kappa^2 u0(0,k) H^4/(4pi)^2).  keep: the switches of KExpansionCC (all True = full calculation)."""
    import corrected_inputs as CI
    if inputs is None:
        inputs = CI.default_inputs(N)
    E = KExpansionCC(N, order=order, keep=keep)
    out = {}
    for T, repd in inputs['tables'].items():
        w = inputs['weights'][T]
        for rep, rows in repd.items():
            if reps is not None and (T, rep) not in reps:
                continue
            rowc, tot = [], 0
            for row in rows:
                r = E.row_rhs(row, w)
                tot += r
                rowc.append(coeff_table(r, M))
            out[(T, rep)] = {'labels': [r[0] for r in rows], 'rows': rowc, 'total': coeff_table(tot, M)}
            if verbose:
                print(f'   assembled {T}\' [{rep}]', flush=True)
    return out


def flat_reference(N, M):
    """flat-representation coefficients {(m, n): A + B ell} per sector (flat_rep.series_coeffs)"""
    import flat_rep as FR
    return {'kinetic': FR.series_coeffs('kinetic', N, M), 'cross': FR.series_coeffs('cross', N, M)}


def contact_test(tot, flat_sec, N, M):
    """Representation test.  Table minus flat representation = contact terms at x = x', whose source is
    sum_n (k eta)^n [A_n + B_n ln(mu^2 eta^2)] (dilatation; notes Sec. 'Representation independence').  Hence:
      off-diagonal (m != n): table coefficient (no ln a) = flat coefficient;
      diagonal (n, n): ln a coefficient = 2 x (coefficient of ell = ln 4mu^2 in flat), no ln^j a with j >= 2;
      no growing terms (m < 0).  Returns (list of violations, dict of diagonal contact values)."""
    import flat_rep as FR
    bad, diag = [], {}
    keys = {(m, n) for (m, j, n) in tot} | set(flat_sec)
    for (m, n) in sorted(keys):
        if m > M or n > N:
            continue
        tab = {j: tot.get((m, j, n), 0) for j in range(0, 6)}
        fl = sp.expand(flat_sec.get((m, n), 0))
        B = sp.expand(fl).coeff(FR.ell)
        A = sp.expand(fl - B*FR.ell)
        if m < 0:
            if any(v != 0 for v in tab.values()):
                bad.append(((m, n), 'growing term', tab))
            continue
        if m != n:
            if sp.simplify(tab[0] - A) != 0 or any(tab[j] != 0 for j in range(1, 6)) or B != 0:
                bad.append(((m, n), f'off-diagonal: table {tab} vs flat {fl}'))
        else:
            if sp.simplify(tab[1] - 2*B) != 0 or any(tab[j] != 0 for j in range(2, 6)):
                bad.append(((m, n), f'diagonal log: table {tab} vs flat {fl}'))
            diag[n] = {'table_const': tab[0], 'flat_const_mu_half': A, 'table_ln_a': tab[1]}
    return bad, diag


def nonfalling(ct):
    """non-falling part {(j, n): c} for a^0 (ln a)^j k^n and the growing part (m < 0)"""
    nf = {(j, n): v for (m, j, n), v in ct.items() if m == 0}
    gr = {(m, j, n): v for (m, j, n), v in ct.items() if m < 0}
    return nf, gr


def corrected_outputs():
    """Final corrected T33 results (sequential pass), for later tasks (machine-readable summary)."""
    R = sp.Rational
    return {
        'statement': '(54) gives the exact non-falling late-time source of (C.27\') for every k: the corrected '
                     'nonlocal kernel contributes no a ln a, a, ln^2 a, ln a and no k-dependent constant; '
                     'the dropped pieces change only falling terms.',
        'kernel_conformal': 'T = -iM~^2_nl = -(kappa^2 H^2/(4pi)^4)[512/Dx^6 + 512 eta eta\'/Dx^8 + 1920 Deta^2/Dx^8]',
        'flat_source': 'R_nl = (eta^2/16) S(eta,k), S smooth at eta = 0 (initial-time boundary terms only): '
                       'R_nl = c2(k)/a^2 + O(1/a^3) for every k (flat representation)',
        'c2_total': '-7 (e^{ik} cos k + i k) + (15/2) k^2 - 5 k^2 e^{ik} (Lam\'(1) - i k Lam(1)),  '
                    'Lam(D) = int_0^D dr cos(kr) ln(mu^2 (D^2 - r^2))',
        'c2_series_total': {0: R(-7), 1: -14*sp.I, 3: -R(16, 3)*sp.I, 4: R(8, 3)},
        'c2_k0': {'kinetic': R(-9), 'cross': R(2), 'total': R(-7)},
        'contact_rule': 'any representation: R = R_flat + sum_n (k eta)^n [A_n + B_n ln(mu^2 eta^2)]; '
                        'non-falling part k-independent',
        'nonfalling_source': 'S_tot = (4pi)^2 c3 + 2/3 (units u0(0,k) H^4/(4pi)^2), k-independent (T32 (5))',
        'u1_secular': {'derived operator (f=1)': 'u0(0,k) (H^2/(4pi)^2) S_tot ln a', 'printed operator (f=3)':
                       'u0(0,k) (H^2/(4pi)^2) (S_tot/3) ln a (inherited T29-1)'},
        'growth': 'none at any k (no a ln a, a, a^2)',
    }


def main_corrected(N=8):
    """sequential pass: corrected inputs; every representation, pairing, u1 for both operators"""
    import corrected_inputs as CI
    import flat_rep as FR
    M = 3
    res = assemble_corrected(N=N, order=3, M=M)
    fl = flat_reference(N, M)
    print(f"T33 sequential pass, corrected inputs, k through k^{N}.  R in units kappa^2 u0(0,k) H^4/(4pi)^2 (nu included),"
          " k = k/H, H = 1")
    print("--- (1) non-falling part of every complete corrected table (all rows, full k dependence) and representation test")
    b0 = {}
    for key, d in res.items():
        T, rep = key
        sec = SECTOR[T]
        bad, diag = contact_test(d['total'], fl[sec] if sec else {}, N, M)
        nf, gr = nonfalling(d['total'])
        b0[key] = nf.get((0, 0), 0)
        extra = {kk: v for kk, v in nf.items() if kk != (0, 0)}
        print(f"   {T}' [{rep:9s}]: non-falling = {b0[key]} at k^0; k-dependent or log non-falling terms: "
              f"{extra if extra else 'NONE'}; growing: {gr if gr else 'NONE'}; representation-test violations: {len(bad)}")
    print("--- (2) pairing with the local H^4 a^2 delta coefficient d3 (T31 (4), T32 (4)); constant source, k-independent")
    tot_pair = CI.LOCAL_4PT_D3
    for key in [('II', 'canonical'), ('II', 'R'), ('III', 'canonical'), ('III', 'R3'), ('III', 'R2'), ('I', 'V5'), ('I', 'V5b')]:
        print(f"   {key[0]}' [{key[1]:9s}]: table constant {b0[key]} + local d3 {CI.LOCAL_D3[key]} = "
              f"{sp.simplify(b0[key] + CI.LOCAL_D3[key])}")
    for T, rep in CI.PRIMARY.items():
        tot_pair += b0[(T, rep)] + CI.LOCAL_D3[(T, rep)]
    print(f"   4-point (T03): {CI.LOCAL_4PT_D3};  TOTAL regulated constant source (c3 = 0): {tot_pair}"
          f"  (T32: {CI.S_TOT_C3_0}); with c3: (4 pi)^2 c3 + {tot_pair}")
    print("--- (3) flat representation (exact in k): coefficient of 1/a^2 of the nonlocal source")
    for sec in ('kinetic', 'cross', 'total'):
        print(f"   {sec}: c2(k) = {FR.c2_closed(sec)}   [L0 = Lam(1), L1 = Lam'(1)]")
    print("   series (total): " + "; ".join(f"k^{n}: {sp.expand(fl['kinetic'].get((2, n), 0) + fl['cross'].get((2, n), 0))}"
                                         for n in range(N + 1)))
    print("--- (4) u1: non-falling particular solution of (theta^2 + f theta + k^2/a^2) u1 = S_tot, per order k^n")
    S = sp.Symbol('S_tot')
    for name, f in CI.FRICTION.items():
        for n in range(N + 1):
            src = {(0, 0): S} if n == 0 else {}
            sol = particular(src, f) if src else {}
            resid = residual_check(src, sol, f) if src else 0
            if n <= 1:
                print(f"   {name} operator (f = {f}), k^{n}: u1 = {fmt(sol, U_KEYS, U_NAMES) if sol else '0'}"
                      f"   [non-falling residual incl. k^2/a^2: {resid}]")
    print("   (units u0(0,k) H^2/(4pi)^2; S_tot = (4pi)^2 c3 + 2/3; the k^n, n >= 1, non-falling sources vanish, so u1 has"
          " no k-dependent secular term)")
    return res


def main_printed(N=6):
    inp = PI.default_inputs()
    inp['NMAX'] = N
    res = assemble(inp)
    print(f"T33 targets, printed inputs, NMAX = {N}.  Source R in units u0(0,k) H^4/(4pi)^2, k = k/H, L = ln a")
    print("weights:", res['weights'])
    for T in inp['tables']:
        print(f"--- Table {T}: non-falling source per order")
        for n in range(N + 1):
            print(f"   k^{n}: {fmt(res['tables'][T][n])}")
    print("--- TOTAL non-falling source per order")
    for n in range(N + 1):
        print(f"   k^{n}: {fmt(res['total'][n])}")
    print("--- structural (exact-in-k) leading coefficients: A = A_F F(k), B = B_h h(k) + B_F F(k)")
    for T in inp['tables']:
        print(f"   Table {T}: {res['structural'][T]}")
    print(f"   TOTAL: A_F = {res['A_tot_F']}, B_h = {res['B_tot_h']}, B_F = {res['B_tot_F']}")
    print("   F series:", res['F_series'])
    print("   h series:", res['h_series'])
    bad = [kk for kk, v in res['struct_check'].items() if v != (0, 0)]
    print("   structural formula vs k-expansion (tables, rows 5-8; other rows must have no a ln a, a):",
          "ALL DIFFERENCES ZERO" if not bad else f"NONZERO: {bad}")
    late = [(key, n) for key, orders in res['rows'].items() for n, dct in orders.items() if n >= 1 and
            (dct.get((0, 2), 0) != 0 or any(sp.sympify(v).has(sp.pi) for v in dct.values()))]
    print("   rows with a ln^2 a or pi^2 term at some order k^n, n >= 1:", late if late else "NONE (every row, every n <= NMAX)")
    print("   non-falling terms outside {a ln a, a, ln^2 a, ln a, 1}:", res['outside_basis'] if res['outside_basis'] else "NONE")
    print(f"--- total non-falling source coefficients summed through k^{N} at k/H = 0.3 and 1")
    for kk in (sp.Rational(3, 10), sp.Integer(1)):
        vals = {key: sp.N(sum(res['total'][n].get(key, 0)*kk**n for n in range(N + 1)), 8) for key in BASIS_SRC}
        print(f"   k={kk}: " + ',  '.join(f"[{NAMES_SRC[key]}] {vals[key]}" for key in BASIS_SRC))
    for name in inp['friction']:
        print(f"--- u1 (non-falling particular solution), {name} operator (friction {inp['friction'][name]}),"
              " units u0(0,k) H^2/(4pi)^2")
        for n in range(N + 1):
            sol, resid = res['u1'][name][n]
            print(f"   k^{n}: {fmt(sol, U_KEYS, U_NAMES)}    [non-falling residual incl. k^2/a^2: {resid}]")


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'corrected':
        main_corrected(int(sys.argv[2]) if len(sys.argv) > 2 else 8)
    else:
        main_printed(int(sys.argv[1]) if len(sys.argv) > 1 else 6)
