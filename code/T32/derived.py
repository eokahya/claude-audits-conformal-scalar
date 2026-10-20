"""derived.py -- T32 derived targets and the assemble(inputs) function.

Purpose
    Recompute the targets of task T32 from an inputs dictionary, so that corrected inputs
    (Totals of Tables VIII-X, coupling weights, mode operator, late-time rule, overall sign,
    local coefficient of (44)) can be propagated mechanically later.

Equations
    C (27) right-hand side built from the Totals of Tables VIII-X  ->  C (56), C (58);
    C (57) u = u~/a;  C (3) kappa^2 = 16 pi G;  C (44) for the local term of (58).

Method (all exact rational arithmetic in sympy)
    1. Source.  With the SK rule M^2_ret = M^2_{++} + M^2_{+-} = i [T(y++) - T(y+-)], where
       T = -i M^2_{++} (nonlocal part) = Table I + Table II + Table III, and the simplification (54),
       the right-hand side of (27) equals  sum_T w_T x (caption quantity of Table T).
       Hence  RHS(27) = (u~0(0,k) H^4/(4 pi)^2) [A a ln a + B a],
       A = sum_T w_T A_T,  B = sum_T w_T B_T  (A_T, B_T = printed Total of Table T).
       The sign factor +1 is verified independently in check_sign_chain.py.
    2. Late-time particular solution of  H^2 (theta^2 + c theta) u~1 = RHS,  theta = a d/da,
       c = 3 (printed (27)) or c = 1 (operator derived from (26)); 'printed' rule = (28) + (31).
    3. kappa^2 u~1 = s (kappa^2 H^2/pi^2) [b1 a ln a + b2 a] u~0(0,k), with b = q/16 where
       u~1 = (H^2/(16 pi^2)) [q1 a ln a + q0 a] u~0(0,k), s = overall sign input.
    4. (58): kappa^2 u~1/a with kappa^2 = 16 pi G:  G H^2 [c1 ln a - c2],  c1 = 16 s b1/pi,
       c2 = -16 s b2/pi;  local term from (44): -c3 G H^2 (Dc4 - 3/4) ln(a)/a with c3 = -16 ell/(pi (Dc4-3/4)).

Expected result
    With the printed Totals, weights (1, 1, 1/12), c = 3 and the printed rules, the bracket of (56)
    is reproduced exactly, b1 = -3603/(2^9 15), b2 = 50033/(2^10 15), but with outer sign s = +1
    (printed: -1).

Sequential pass (corrected inputs, corrected_inputs.py)
    assemble_corrected(inputs) adds to the nonlocal a ln a, a source (corrected Totals of Tables VIII'-X',
    all 0 in the paper format, T31) the complete late-time constant source within (54):
        S_tot = (4 pi)^2 c3 + [regulated constant] = (4 pi)^2 c3 + 2/3          (units u~0 H^4/(4 pi)^2),
    c3 = full finite coefficient of Delta L3 in C (10) (d3 has no pole, T28).  The regulated constant is the
    booking-independent sum 4-point 2 + cross -5/3 + Paper A 1/3 + kinetic 0 (T31 (4)); equivalently
    S_tot = (4 pi)^2 Delta c3 - 2369/60 in T28's bookkeeping (c3 = -d3 + Delta c3, d3 = 803/20).
    With the derived operator (c = 1) a constant source S gives S ln a / H^2, so
        u~ -> u~0(0,k) {1 + (kappa^2 H^2/16 pi^2) S_tot ln a + O(kappa^2 H^2)} + falling terms,
        u_CC = u~/a -> (1/sqrt(2k)) {1/a + (G H^2/pi)(16 pi^2 c3 + 2/3) ln(a)/a + O(G H^2/a)}.
    corrected_outputs() returns these results; decomposition() splits printed (56) -> step value from the
    printed inputs (T32-1) -> T29 operator/rules -> corrected Totals.
    Run `python3 derived.py` (runtime ~1 s).
"""
import sympy as sp
from printed_inputs import INPUTS, a, La, H, G, dc4, D

R = sp.Rational
pi = sp.pi

DEFAULT_INPUTS = {
    'totals': dict(VIII=INPUTS['Totals']['VIII'], IX=INPUTS['Totals']['IX'], X=INPUTS['Totals']['X']),
    # effective weights applied to the printed Totals (Table VIII already contains 1/144, see
    # check_totals_inputs.py; Table X does not contain 1/12):
    'weights': dict(VIII=sp.Integer(1), IX=sp.Integer(1), X=INPUTS['AppA_sentence']['w_III'].subs(D, 4)),
    'friction': INPUTS['C27']['friction'],      # c in [d_t^2 + c H d_t + k^2/a^2]
    'rule': 'printed',                           # 'printed' = (28)+(31); 'exact' = exact particular solution
    'sign': +1,                                  # +1 = sign implied by (27) + captions + SK rule
    'ell': INPUTS['C44']['ell'],                 # (44): coeff of ln a in kappa^2 u~1local/u~0 [kappa^2 H^2/pi^2]
    'local_from_constant_source': True,          # (44) assumed to come from a constant source via (29)
}


def lc(expr, c):
    """Apply theta^2 + c theta (theta = a d/da) to an expression in a (H = 1)."""
    th = lambda f: sp.expand(a*sp.diff(f, a))
    return sp.expand(th(th(expr)) + c*th(expr))


def particular(c, p1, p0, rule='exact'):
    """Particular solution u = a (q1 ln a + q0) of (theta^2 + c theta) u = a (p1 ln a + p0), H = 1.

    rule='exact'  : exact solution for the operator with friction c.
    rule='printed': the printed rules (28) and (31) (they are meant for c = 3)."""
    if rule == 'printed':
        q1 = sp.sympify(p1)/4
        q0 = (sp.sympify(p0) - sp.sympify(p1))/4
        return q1, q0
    q1 = sp.sympify(p1)/(1 + c)
    q0 = (sp.sympify(p0) - q1*(2 + c))/(1 + c)
    return sp.simplify(q1), sp.simplify(q0)


def assemble(inputs=None):
    """Recompute the T32 targets from an inputs dictionary (keys as in DEFAULT_INPUTS)."""
    inp = dict(DEFAULT_INPUTS)
    inp.update(inputs or {})
    tot, w = inp['totals'], inp['weights']
    A = sp.sympify(sum(sp.sympify(w[T])*sp.sympify(tot[T][0]) for T in ('VIII', 'IX', 'X')))
    B = sp.sympify(sum(sp.sympify(w[T])*sp.sympify(tot[T][1]) for T in ('VIII', 'IX', 'X')))
    c, s = inp['friction'], inp['sign']
    q1, q0 = particular(c, A, B, inp['rule'])            # u~1 = (H^2/16pi^2)[q1 a ln a + q0 a] u~0
    b1, b2 = q1/16, q0/16                                 # kappa^2 u~1 = s (k^2H^2/pi^2)[b1 a ln a + b2 a] u~0
    ell = inp['ell']
    if inp['local_from_constant_source']:
        ell = sp.simplify(ell*3/c)                        # constant source S gives S ln a/(c H^2)
    out = {
        'A': A, 'B': B, 'q': (q1, q0),
        'C56': dict(outer_sign=s, b1=sp.sympify(b1), b2=sp.sympify(b2)),
        # printed form of (58): G H^2 [c1 ln a - c2 - c3 (Dc4-3/4) ln(a)/a]
        'C58': dict(c1=sp.simplify(16*s*b1/pi), c2=sp.simplify(-16*s*b2/pi),
                    c3=sp.simplify(-16*ell/(pi*(dc4 - R(3, 4))))),
        'local_ell': ell,
        # explicit expressions (u~0(0,k) = 1/sqrt(2k) factored out)
        'u_tilde_bracket': sp.expand(1 + s*sp.Symbol('kappa2')*H**2/pi**2*(b1*a*La + b2*a)),
        'u_CC_bracket': sp.expand(1/a + G*H**2*(16*s*(b1*La + b2)/pi + 16*ell*La/(pi*a))),
    }
    return out


def fmt56(res):
    o = res['C56']
    sg = '+' if o['outer_sign'] > 0 else '-'
    return f"u~ ~ (1/sqrt(2k)) {{1 {sg} (kappa^2 H^2/pi^2) [ ({o['b1']}) a ln a + ({o['b2']}) a ]}}"


def fmt58(res):
    o = res['C58']
    return f"u_CC ~ (1/sqrt(2k)) {{1/a + G H^2 [ ({o['c1']}) ln a - ({o['c2']}) - ({o['c3']}) (Dc4-3/4) ln(a)/a ]}}"



# --------------------------------------------------------------------------- sequential pass (corrected inputs)
c3, Dc3 = sp.symbols('c_3 Delta_c3', real=True)


def regulated_constant(pairing=None):
    """Booking-independent regulated constant source (c3 = 0), units u~0 H^4/(4 pi)^2 (T31 (4))."""
    from corrected_inputs import CORRECTED
    p = pairing or CORRECTED['pairing']
    kin = p['kinetic']['d3'] + p['kinetic']['table']
    crR2 = p['cross_R2']['d3'] + p['cross_R2']['table']
    crR3 = p['cross_R3']['d3'] + p['cross_R3']['table']
    aV5 = p['A_V5']['d3'] + p['A_V5']['table']
    aV5b = p['A_V5b']['d3'] + p['A_V5b']['table']
    assert crR2 == crR3 and aV5 == aV5b, 'pairing is booking dependent'
    return dict(kinetic=kin, cross=crR3, A=aV5, four_point=p['four_point'],
                total=sp.nsimplify(kin + crR3 + aV5 + p['four_point']))


def assemble_corrected(inputs=None):
    """Late-time u~ and u_CC from corrected inputs.

    keys: 'totals' (paper-format (A_T, B_T), nu included), 'friction' c, 'S_tot' (constant source,
    units u~0 H^4/(4 pi)^2; default (4 pi)^2 c3 + regulated constant)."""
    from corrected_inputs import CORRECTED
    inp = dict(totals={T: CORRECTED['totals_paper_format'][T] for T in ('VIII', 'IX', 'X')},
               friction=CORRECTED['operator']['friction'],
               S_tot=(4*pi)**2*c3 + regulated_constant()['total'])
    inp.update(inputs or {})
    A = sp.nsimplify(sum(sp.sympify(inp['totals'][T][0]) for T in ('VIII', 'IX', 'X')))
    B = sp.nsimplify(sum(sp.sympify(inp['totals'][T][1]) for T in ('VIII', 'IX', 'X')))
    c = inp['friction']
    q1, q0 = particular(c, A, B, 'exact')
    lncoef = sp.simplify(inp['S_tot']/c)        # constant source S -> S ln a/(c H^2)
    kap2 = sp.Symbol('kappa2', positive=True)
    u_t = sp.expand(1 + kap2*H**2/(16*pi**2)*(q1*a*La + q0*a + lncoef*La))
    u_cc = sp.expand((u_t/a).subs(kap2, 16*pi*G))
    return dict(A=A, B=B, q=(q1, q0), S_tot=inp['S_tot'], lncoef=lncoef, u_tilde_bracket=u_t, u_CC_bracket=u_cc)


def corrected_outputs():
    """Final corrected T32 results (sequential pass)."""
    from corrected_inputs import CORRECTED
    reg = regulated_constant()
    res = assemble_corrected()
    d3fin = CORRECTED['d3_total_T28']['finite']
    S_T28 = sp.nsimplify(res['S_tot'].subs(c3, (Dc3*(4*pi)**2 - d3fin)/(4*pi)**2))   # c3 = -d3 + Delta c3
    kap2 = sp.Symbol('kappa2', positive=True)
    return {
        'regulated_constant': reg,
        'S_tot(c3)': res['S_tot'],
        'S_tot(Delta c3), T28 bookkeeping': sp.expand(S_T28),
        "nonlocal a ln a, a coefficients (56')": res['q'],
        "u~ bracket (44')+(56')": res['u_tilde_bracket'],
        "u_CC bracket (58')": res['u_CC_bracket'],
        'ln a coefficient in u~/u~0': sp.expand(kap2*H**2/(16*pi**2)*res['lncoef']),
        'mass shift delta m^2': sp.expand(-kap2*H**4*res['lncoef']/(16*pi**2)),
        'c3 = 0 scheme: ln a coefficient of u~/u~0 (G units)':
            sp.simplify((kap2*H**2/(16*pi**2)*res['lncoef']).subs(c3, 0).subs(kap2, 16*pi*G)),
        'c3 for vanishing mass shift': sp.solve(res['S_tot'], c3)[0],
    }


def decomposition():
    """Printed (56) -> step from the printed inputs (T32-1) -> T31 step Totals -> T29 operator/rules -> corrected.

    Rows: (label, outer sign s, b1, b2) of kappa^2 u~1 = s (kappa^2 H^2/pi^2)[b1 a ln a + b2 a] u~0."""
    from printed_inputs import PRINTED_TARGETS
    from inputs_variants import VARIANTS
    P = PRINTED_TARGETS['C56']
    step = assemble()                                       # printed Totals, (1,1,1/12), c=3, printed rules, s=+1
    t31 = assemble(dict(totals=VARIANTS['D']()))            # Totals recomputed from the printed tables (T31 step)
    t29 = assemble(dict(totals=VARIANTS['D'](), friction=1, rule='exact'))   # + T29-1, T29-2
    full = assemble_corrected()                             # corrected input tables (T31 corrected Totals = 0)
    return [
        ('printed (56) = Erratum (6)', P['outer_sign'], P['X1'], P['X2']),
        ('step from printed inputs (paper rules)', step['C56']['outer_sign'], step['C56']['b1'], step['C56']['b2']),
        ('+ T31 step Totals (T31-2..T31-6 new parts)', t31['C56']['outer_sign'], t31['C56']['b1'], t31['C56']['b2']),
        ('+ T29 operator and rules (c=1)', t29['C56']['outer_sign'], t29['C56']['b1'], t29['C56']['b2']),
        ('+ corrected input tables: fully corrected', +1, full['q'][0]/16, full['q'][1]/16),
    ]


if __name__ == '__main__':
    res = assemble()
    print('Default inputs: printed Totals, weights (1, 1, 1/12), printed operator c = 3, printed rules (28),(31),')
    print('sign s = +1 (implied by (27), the captions of Tables VIII-X and the SK rule).')
    print('A =', res['A'], '  B =', res['B'], '  B - A =', res['B'] - res['A'])
    print(fmt56(res))
    print('   b1 =', res['C56']['b1'], '= -3603/(2^9*15)?', res['C56']['b1'] == -R(3603, 2**9*15))
    print('   b2 =', res['C56']['b2'], '= 50033/(2^10*15)?', res['C56']['b2'] == R(50033, 2**10*15))
    print(fmt58(res))
    print()
    for lab, upd in [('exact particular solution, printed operator c=3', dict(rule='exact')),
                     ('exact particular solution, derived operator c=1', dict(rule='exact', friction=1))]:
        r = assemble(upd)
        print(lab + ':')
        print('  ', fmt56(r))
        print('  ', fmt58(r))
    print()
    print('SEQUENTIAL PASS: corrected inputs (corrected_inputs.py)')
    print('decomposition of the (56) bracket, kappa^2 u~1 = s (kappa^2 H^2/pi^2)[b1 a ln a + b2 a] u~0:')
    for lab, s, b1, b2 in decomposition():
        print(f'   {lab:42s} s = {s:+d}   b1 = {str(b1):>14s}   b2 = {str(b2):>16s}')
    for kk, v in corrected_outputs().items():
        print(f'   {kk}: {v}')
