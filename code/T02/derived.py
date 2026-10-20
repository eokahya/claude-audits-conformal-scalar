"""derived.py -- Task T02: assemble(inputs) recomputes the T02 targets from a dictionary of printed inputs, so that a
later correction of an input can be propagated by calling assemble() with the corrected value.

Purpose
    Re-derivation engine (not a check of a printed target by itself; the comparison is done in __main__).

Inputs (keys of printed_inputs.PRINTED_INPUTS; values are SymPy expressions in D, H, n)
    Rhat, xi, k, P_c1, P_c2, P_c3, P_cB, P_cC, mB2, mC2, TA_1, TA_2, TB, TC, TC_f, A_c1, A_an, A_nonan,
    cf_c0, B_an, B_nonan, C_an, C_nonan, flat_norm.

Targets returned (dict)
    A48_c0           first coefficient of A(y) forced by the recursion from A_c1               [A (48), B (46)]
    A_source_ok      the analytic tower of A reproduces the source (D-1)k of Box k ln(aa')
    B_series_ok, C_series_ok   recursions of both towers hold for all n (symbolic n)          [A (49)-(50), B (47)-(48)]
    xiRhat           conformal mass term; F_mass_ok: Box F = xi Rhat F                          [A (34)]
    box_d0           coefficient of a^-1 d0 in Box (from sqrt(-ghat) = a^D, ghat^{mu nu} = a^-2 eta)  [A (62), B (55)]
    flat_norm_req    normalization of the flat propagator forced by d^2 iDelta = i delta^D       [A (63), B (175)]
    A63_prefactor    coefficient of (Delta x^2)^(1-D/2) implied by flat_norm (input)            [A (63)]
    local_F, local_A, local_cf   delta coefficients of d0 d0' acting on F, A (with A48_c0), (aa')^(D/2-1) F   [B (60)]
    T_algebra_ok     P_I.T^J = delta_IJ-pieces summing to the identity, D = 4, 5                 [A (41), B (39)]
    T_sum_flat_ok    T^A + T^B + T^C = flat de Donder tensor (what printed B (29) would give)

Method
    Same algebra as check_series.py / check_tensor.py / check_delta.py, written as functions of the inputs.
Expected result
    With the printed inputs: A48_c0 = Gamma(D/2-1), all flags True, box_d0 = -(D-2)H, local_F = i a^(2-D), local_cf = i.
    Sequential pass: the corrected inputs (printed_inputs.CORRECTED_INPUTS; no ledger entry touches a T02 input)
    give identical results.
Runtime
    about 5 s.
"""
import itertools
import sympy as sp
from printed_inputs import PRINTED_INPUTS, PRINTED_TARGETS, CORRECTED_INPUTS, LEDGER_APPLIED, D, H, n

G = sp.gamma
a = sp.Symbol('a', positive=True)


def _L0(s):
    return s*(s - 1 + D/2), -s*(s - 1 + D)


def _zero(e):
    return sp.simplify(sp.gammasimp(e)) == 0


def _tower_ok(e_of_m, a_of_n, mu, m_start_e=0, n_start_a=0):
    """recursions (symbolic index) of the non-analytic tower e_m z^(m+1-D/2) and the analytic tower a_n z^n."""
    m = sp.Symbol('m')
    rel_e = e_of_m(m + 1)*_L0(m + 2 - D/2)[0] + e_of_m(m)*(_L0(m + 1 - D/2)[1] - mu)
    rel_a = a_of_n(m + 1)*_L0(m + 1)[0] + a_of_n(m)*(_L0(m)[1] - mu)
    return _zero(rel_e/e_of_m(m)) and _zero(rel_a/a_of_n(m))


def _T_algebra(inp, Dv):
    d = sp.Integer(Dv)
    sub = lambda e: sp.sympify(e).subs(D, d)
    R = range(Dv)
    eta = [[(-1 if m == 0 else 1) if m == q else 0 for q in R] for m in R]
    u = [1 if m == 0 else 0 for m in R]
    eb = [[eta[m][q] + u[m]*u[q] for q in R] for m in R]
    db = [[(1 if (m == q and m > 0) else 0) for q in R] for m in R]
    c1, c2, c3, cB, cC = (sub(inp[x]) for x in ('P_c1', 'P_c2', 'P_c3', 'P_cB', 'P_cC'))
    PA = lambda m, q, r, s: c1*(db[m][r]*db[q][s] + db[m][s]*db[q][r])/2 + c2*eta[m][q]*eta[r][s] + c3*u[m]*u[q]*u[r]*u[s]
    PB = lambda m, q, r, s: cB*(u[m]*db[q][r]*u[s] + u[q]*db[m][r]*u[s] + u[m]*db[q][s]*u[r] + u[q]*db[m][s]*u[r])/4
    PC = lambda m, q, r, s: cC*u[m]*u[q]*u[r]*u[s]
    tA1, tA2, tB, tC, tCf = (sub(inp[x]) for x in ('TA_1', 'TA_2', 'TB', 'TC', 'TC_f'))
    TA = lambda m, q, r, s: tA1*(eb[m][r]*eb[s][q] + eb[m][s]*eb[r][q])/2 + tA2*eb[m][q]*eb[r][s]
    TB = lambda m, q, r, s: tB*(u[m]*eb[q][r]*u[s] + u[q]*eb[m][r]*u[s] + u[m]*eb[q][s]*u[r] + u[q]*eb[m][s]*u[r])/4
    f = lambda m, q: tCf*u[m]*u[q] + eb[m][q]
    TC = lambda m, q, r, s: tC*f(m, q)*f(r, s)
    up = lambda T: (lambda r, s, x, y: eta[x][x]*eta[y][y]*T(r, s, x, y))
    Ps, Ts = (PA, PB, PC), [up(T) for T in (TA, TB, TC)]
    ok = True
    for (m, q, x, y) in itertools.product(R, R, R, R):
        M = [[sum(P(m, q, r, s)*T(r, s, x, y) for r in R for s in R) for T in Ts] for P in Ps]
        ident = sp.Rational(1, 2)*((m == x)*(q == y) + (m == y)*(q == x))
        if any(sp.simplify(M[I][J]) != 0 for I in range(3) for J in range(3) if I != J):
            ok = False
        if sp.simplify(M[0][0] + M[1][1] + M[2][2] - ident) != 0:
            ok = False
    flat = all(sp.simplify(TA(*kk) + TB(*kk) + TC(*kk) - (eta[kk[0]][kk[2]]*eta[kk[3]][kk[1]] + eta[kk[0]][kk[3]]*eta[kk[2]][kk[1]]
                                                         - 2/(d - 2)*eta[kk[0]][kk[1]]*eta[kk[2]][kk[3]])) == 0
               for kk in itertools.product(R, R, R, R))
    return ok, flat


def assemble(inputs):
    """inputs: dict name -> SymPy expression (same keys as PRINTED_INPUTS, values without the source string)."""
    out = {}
    # --- A(y): first coefficient forced by the recursion; source term
    c1 = inputs['A_c1']
    c0 = sp.gammasimp(-c1*_L0(2 - D/2)[0]/_L0(1 - D/2)[1])
    out['A48_c0'] = sp.simplify(c0)
    a1 = inputs['A_an'].subs(n, 1)
    src_needed = sp.gammasimp((D - 1)*inputs['k']/(H**(D - 2)/(4*sp.pi)**(D/2)))
    out['A_source_ok'] = _zero(a1*_L0(1)[0] - src_needed)
    eA = lambda m: inputs['A_nonan'].subs(n, m - 1)          # m >= 1 (m = 1 is the c1 member)
    out['A_nonan_ok'] = _tower_ok(eA, lambda m: inputs['A_an'].subs(n, m), 0) and _zero(eA(1) - c1)
    # --- B, C (iDelta_cf read as F(y), coefficient cf_c0)
    muB, muC = sp.simplify(inputs['mB2']/H**2), sp.simplify(inputs['mC2']/H**2)
    out['B_series_ok'] = (_tower_ok(lambda m: inputs['B_nonan'].subs(n, m - 1), lambda m: inputs['B_an'].subs(n, m), muB)
                          and _zero(inputs['B_nonan'].subs(n, -1) - inputs['cf_c0']))
    out['C_series_ok'] = (_tower_ok(lambda m: inputs['C_nonan'].subs(n, m - 1), lambda m: inputs['C_an'].subs(n, m), muC)
                          and _zero(inputs['C_nonan'].subs(n, -1) - inputs['cf_c0']))
    # --- conformal mass
    xiR = sp.simplify(inputs['xi']*inputs['Rhat'])
    out['xiRhat'] = xiR
    out['F_mass_ok'] = _zero(H**2*_L0(1 - D/2)[1] - xiR)        # Box y^(1-D/2) = H^2 B_{1-D/2} y^(1-D/2)
    # --- Box from sqrt(-ghat) = a^D, ghat^{mu nu} = a^-2 eta^{mu nu}:  a^-D d0(a^(D-2) d0) -> (D-2) H a^-1 d0 with sign -
    out['box_d0'] = -(D - 2)*H
    # --- flat normalization from d^2 iDelta = i delta^D (nascent delta: weight pi^(D/2)/Gamma(D/2))
    cnorm = sp.Symbol('cnorm')
    coeff = 4*sp.I*cnorm*(D/2 - 1)*sp.pi**(D/2)/G(D/2)           # [d^2 (c X^(1-D/2))]_sing = this * delta^D
    out['flat_norm_req'] = sp.gammasimp(sp.solve(sp.Eq(coeff, sp.I), cnorm)[0])
    out['A63_prefactor'] = sp.simplify(inputs['flat_norm'])
    # --- local terms: [d0 d0' (N c0 (4/y)^(D/2-1))]_sing = i c0 (D/2-1)/Gamma(D/2) a^(2-D) delta^D
    loc = lambda cc: sp.simplify(sp.gammasimp(sp.I*cc*(D/2 - 1)/G(D/2)))*a**(2 - D)
    out['local_F'] = loc(inputs['cf_c0'])
    out['local_A'] = loc(c0)
    out['local_cf'] = sp.simplify(loc(inputs['cf_c0'])*a**(D - 2))   # times (aa')^(D/2-1) at a' = a
    # --- tensor algebra
    r4, f4 = _T_algebra(inputs, 4)
    r5, f5 = _T_algebra(inputs, 5)
    out['T_algebra_ok'] = r4 and r5
    out['T_sum_flat_ok'] = f4 and f5
    return out


if __name__ == '__main__':
    inp = {kk: v for kk, (v, _) in PRINTED_INPUTS.items() if v is not None}
    res = assemble(inp)
    for kk, v in res.items():
        print(f'{kk:15s} {v}')
    print('-- comparison with printed targets --')
    print('A (48) first coefficient: printed', PRINTED_TARGETS['A48_c0'][0], ' derived', res['A48_c0'],
          ' agree:', _zero(PRINTED_TARGETS['A48_c0'][0] - res['A48_c0']))
    print('A (62)/B (55) a^-1 d0 coefficient: printed', PRINTED_TARGETS['A62_box_d0'][0], ' derived', res['box_d0'])
    print('C (12) (D=4):', PRINTED_TARGETS['C12_box_d0'][0], ' derived at D=4:', res['box_d0'].subs(D, 4))
    print('A (63) prefactor: printed', PRINTED_TARGETS['A63_prefactor'][0], ' = flat_norm (B 175)?',
          _zero(PRINTED_TARGETS['A63_prefactor'][0] - res['A63_prefactor']), '; = flat_norm_req?',
          _zero(PRINTED_TARGETS['A63_prefactor'][0] - res['flat_norm_req']))
    print('B (60) local coefficient: printed i a^(2-D); derived', res['local_A'], '(A),', res['local_F'], '(F),',
          res['local_cf'], "((aa')^(D/2-1)F)")
    # propagation example: KW07's printed first coefficient used as the leading coefficient of A
    print('-- propagation example: leading coefficient of A = KW07 printed Gamma(D/2-1)/(D/2-1) --')
    print('   local coefficient would be', sp.simplify(sp.gammasimp(sp.I*inp['A_c0_KW07printed']*(D/2 - 1)/G(D/2)))*a**(2 - D))
    # sequential pass: re-run with the corrected inputs (ledger entries of earlier tasks applied)
    cinp = {kk: v for kk, (v, _) in CORRECTED_INPUTS.items() if v is not None}
    cres = assemble(cinp)
    same = all((cres[kk] == res[kk]) if isinstance(res[kk], bool) else _zero(sp.sympify(cres[kk]) - sp.sympify(res[kk]))
               for kk in res)
    print('-- sequential pass: ledger applied', LEDGER_APPLIED, '--')
    print('   corrected inputs differ from printed inputs:', cinp != inp, '; corrected results identical to printed-input results:', same)
