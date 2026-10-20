"""derived.py -- T30: the derived targets of Paper C (45)-(55), Tables IV-VII and (C1)-(C2), and
assemble(inputs), which recomputes all of them from an inputs dictionary (so that corrections of
printed inputs can be propagated later).

Inputs dictionary (DEFAULT_INPUTS; every key traced to a printed equation):
    box_friction : c in Box = a^-2[-d0^2 - c a H d0 + Lap]                        (C (12): c = 2)
    a_init       : a(eta_i), eta_i = -1/H                                          (C (20): 1)
    dln          : ln(y++/4) - ln(y+-/4) inside the past light cone                (from C (15),(16): 2 pi i)
    S_header     : normalization of the key integrals, S_K = S_header int d^4x' a'^K Delta f
                                                                                   (Tables IV-VII: -i H^4/16pi^2)
    src_pref     : prefactor of (55) as obtained from C (27) rhs, (43), (54):
                   -u0(0,k) i H^8 a^(4-K)/(4pi)^4  (per unit table coefficient)    (derived in the notes)
    order        : expansion order in 1/a for the tables
    Ks           : weights K

Targets returned by assemble():
    'identities'   : constants of (45), (46) solved from the Box of (12)
    'C47'          : coefficients of -[a^2 d_a^2 + . a d_a + . k^2/(a^2H^2)]
    'tables_gen'   : S_K[f], generating-function route (skint.S)
    'tables_id'    : S_K[1/x], S_K[ln x/x] from the identities (45)-(46) acting with Dop (route B)
    'C55_ratio'    : src_pref / S_header -> the factor multiplying a^(4-K) Dop^N S_K in (55)
    'C1_steps'     : prefactors of Steps 4-7 in (C1), result of (C1), (C2)

Run `python3 derived.py` to print the default-input targets.  Runtime ~5 s.
"""
import sympy as sp
import skint
from skint import a, La

H, k = sp.symbols('H k', positive=True)
Y, Lsym = sp.symbols('y L')          # y and L = ln(y/4) as independent symbols

DEFAULT_INPUTS = {
    'box_friction': sp.Integer(2),
    'a_init': sp.Integer(1),
    'dln': 2*sp.pi*sp.I,
    'S_header': -sp.I*H**4/(16*sp.pi**2),
    'src_pref': -sp.I*H**8/(4*sp.pi)**4,
    'order': 4,
    'Ks': (1, 2, 3, 4),
}

FUNCS = ('1/x', 'lnx/x', 'lnx', 'ln2x')


# ------------------------------------------------------------------ operators from (12)
def box_on_y(fexpr, c):
    """Box f(y)/H^2 for f = f(y, L), L = ln(y/4): (4y - y^2) f'' + (c+2)(2-y) f'  (c = D-2)."""
    d1 = sp.diff(fexpr, Y) + sp.diff(fexpr, Lsym)/Y
    d2 = sp.diff(d1, Y) + sp.diff(d1, Lsym)/Y
    return sp.expand((4*Y - Y**2)*d2 + (c + 2)*(2 - Y)*d1)


def identity_coeffs(c):
    """solve 4/y = p1 Box ln + p0  and  4 L/y = q2 Box(L^2/2 - L) + q1 Box L + qL L + q0  for constants."""
    B1 = box_on_y(Lsym, c)
    B2 = box_on_y(Lsym**2/2 - Lsym, c)
    p1, p0, q2, q1, qL, q0 = sp.symbols('p1 p0 q2 q1 qL q0')
    e1 = sp.expand(4/Y - p1*B1 - p0)
    e2 = sp.expand(4*Lsym/Y - q2*B2 - q1*B1 - qL*Lsym - q0)
    eqs1 = sp.Poly(sp.expand(e1*Y), Y, Lsym).coeffs()
    eqs2 = sp.Poly(sp.expand(e2*Y), Y, Lsym).coeffs()
    s1 = sp.solve(eqs1, [p1, p0], dict=True)
    s2 = sp.solve(eqs2, [q2, q1, qL, q0], dict=True)
    return (s1[0] if s1 else None), (s2[0] if s2 else None)


def C47_coeffs(c):
    """(12) with a = -1/(H eta): d0 = H a^2 d_a, so a^2 Box/H^2 on F(a) e^{ikx} gives
       -[a^2 F'' + (2 + c) a F' + k^2/(a^2 H^2) F]."""
    eta = sp.Symbol('eta', negative=True)
    A = sp.Symbol('A', positive=True)
    F = sp.Function('F')
    aa = -1/(H*eta)
    expr = (-sp.diff(F(aa), eta, 2) - c*aa*H*sp.diff(F(aa), eta) - k**2*F(aa))/aa**2/H**2
    expr = sp.simplify(expr.subs(eta, -1/(H*A)))
    # extract coefficients by test functions F = A^n
    n = sp.Symbol('n')
    test = sp.simplify(expr.replace(F, sp.Lambda(A, A**n)).doit()/A**n)
    # test = -[n(n-1) + beta n + k2c k^2/(A^2H^2)]
    poly = sp.expand(-test)
    k2c = sp.simplify(poly.coeff(k, 2)*A**2*H**2)
    rest = sp.expand(poly - poly.coeff(k, 2)*k**2)
    beta = sp.simplify(rest.coeff(n, 1) + 1)          # n(n-1) + beta n = n^2 + (beta-1) n
    alpha = sp.simplify(rest.coeff(n, 2))
    return {'a2d2': alpha, 'ad': beta, 'k2': k2c}


def make_Dop(c):
    """Box/H^2 at k = 0 on functions of a (La = ln a): -(a^2 d_a^2 + (2+c) a d_a)."""
    def Dop(f):
        return sp.expand(-(a**2*skint.d_a(skint.d_a(f)) + (2 + c)*a*skint.d_a(f)))
    return Dop


# ------------------------------------------------------------------ routes
def tables_generating(Ks, order, a_init):
    return {K: {f: skint.S(K, f, order=order, a_init=a_init) for f in FUNCS} for K in Ks}


def tables_identity(Ks, order, a_init, c):
    """route B: 1/x and ln x/x from (45)-(46) (constants solved for the given Box), ln x, ln^2 x from skint."""
    s1, s2 = identity_coeffs(c)
    Dop = make_Dop(c)
    out = {}
    for K in Ks:
        Sl = skint.S(K, 'lnx', order=order + 1, a_init=a_init)
        Sl2 = skint.S(K, 'ln2x', order=order + 1, a_init=a_init)
        r = {}
        if s1 is not None:
            r['1/x'] = skint.truncate(s1[sp.Symbol('p1')]*Dop(Sl), order)   # constant p0 is analytic -> drops
        if s2 is not None:
            q2, q1, qL = (s2[sp.Symbol(nm)] for nm in ('q2', 'q1', 'qL'))
            r['lnx/x'] = skint.truncate(q2*Dop(Sl2/2 - Sl) + q1*Dop(Sl) + qL*Sl, order)
        out[K] = r
    return out


def C1_steps(inp):
    """Appendix C, (C1): prefactors of Steps 4-7 and the results (C1), (C2) (K = 3)."""
    z, ap = sp.symbols('z ap', positive=True)
    step45 = sp.simplify(inp['dln']*4*sp.pi)                       # Delta ln x  x  angular 4 pi
    zint = sp.integrate(z**2, (z, 0, 1))
    # d eta' = da'/(H a'^2), Deta^3 = H^-3 (1/a'-1/a)^3
    step6 = sp.simplify(step45*zint/H**4)
    power6 = 3 - 2
    I3 = sp.integrate(ap**power6*(1/ap - 1/a)**3, (ap, inp['a_init'], a))
    I3 = sp.expand(sp.expand_log(I3, force=True).subs(sp.log(a), La))
    Dop = make_Dop(inp['box_friction'])
    s1, _ = identity_coeffs(inp['box_friction'])
    C1 = sp.expand(step6*s1[sp.Symbol('p1')]*Dop(I3))
    S3 = skint.S(3, '1/x', order=2, a_init=inp['a_init'])
    S3l = skint.S(3, 'lnx/x', order=2, a_init=inp['a_init'])
    return {'step45_pref': step45, 'step6_pref': step6, 'step6_power': power6, 'I3': I3,
            'C1_full': C1, 'C1_from_S3': sp.expand(S3/inp['S_header']),
            'C2_from_S3': sp.expand(S3l/inp['S_header'])}


def assemble(inputs=None):
    inp = dict(DEFAULT_INPUTS)
    inp.update(inputs or {})
    c = inp['box_friction']
    out = {}
    s1, s2 = identity_coeffs(c)
    out['identities'] = {'C45': s1, 'C46': s2}
    out['C47'] = C47_coeffs(c)
    out['tables_gen'] = tables_generating(inp['Ks'], inp['order'], inp['a_init'])
    out['tables_id'] = tables_identity(inp['Ks'], inp['order'], inp['a_init'], c)
    out['C55_ratio'] = sp.simplify(inp['src_pref']/inp['S_header'])
    out['C1_steps'] = C1_steps(inp)
    return out


def corrected_outputs():
    """T30 corrected outputs (sequential pass).  Strings are exact; H = 1 in the S_K expansions."""
    tabs = tables_generating((1, 2, 3, 4), 2, 1)
    return {
        'S_K_definition': 'S_K[f] = -(i H^4/16 pi^2) int_{eta_i}^0 deta\' a\'^K int d^3x\' {f(y++/4) - f(y+-/4)}',
        'S_K_exact_through_a^-2': {K: {f: str(skint.truncate(tabs[K][f], 2)) for f in FUNCS} for K in tabs},
        'master_1/x': 'S_K[1/x] = -(1/a) int_1^a da\' a\'^(K-3) (1/a\' - 1/a)',
        'master_lnx': 'S_K[ln x] = (1/6) int_1^a da\' a\'^(K-2) (1/a\' - 1/a)^3',
        'generating_function': 'S_K[x^lam] = g(lam) int_1^a da\' a\'^(K-2)(1/a\'-1/a)^3 X0^lam, '
                               'g = sin(pi lam) Gamma(3/2) Gamma(lam+1)/(4 pi Gamma(lam+5/2)), X0 = (a-a\')^2/(4aa\')',
        'C55': '(55) = nu c u0(0,k) H^4/(4pi)^2 a^(4-K) Dop^N S_K[f], Dop = -(a^2 d_a^2 + 4 a d_a); '
               'nu = 1 (Table II\'), 1/12 (Table III\'), Table I\' = 0 (nu would be -1/36)',
        'Dop_rules': 'Dop a^n = -n(n+3) a^n; Dop(a^n ln a) = -n(n+3) a^n ln a - (2n+3) a^n',
        'W2_pair': '(aa\')^2(a-a\')^2 H^4 /x^2 -> a^2 S_2 - 2a S_3 + S_4 = -2(ln a - 1 + 1/a) (continuation, g(-2) = -1/8)',
        'null_relation': 'a S_3[Pg] + a^2 S_2[Qg] + S_4[Qg] = 0 for g = y^lam (eps1 null relation respects (54))',
        'late_time_corrected_sources': {'T24 canonical': '5/2', 'T24 rep R (nabla^2 dropped)': '-265/6',
                                        'T26 canonical x 1/12': '0', 'T26 R3 x 1/12': '0',
                                        'units': 'coefficient of u0(0,k) H^4/(4pi)^2, exact through O(a^0)',
                                        'growing terms (a ln a, a, ln^2 a, ln a)': 'none in any representation'},
        'k_over_H_correction': 'u0(eta\') = u0(0)[1 + i k/(H a\') + ...]: weight a\'^K -> (ik/H) a\'^(K-1); '
                               'contributes 0 through O(a^0) for the corrected rows',
    }


if __name__ == '__main__':
    res = assemble()
    print('identities (45),(46):', res['identities'])
    print('(47) coefficients    :', res['C47'])
    print('(55): source = table coeff x u0(0,k) x', res['C55_ratio'], 'x a^(4-K) Dop^N S_K')
    for K in DEFAULT_INPUTS['Ks']:
        for f in FUNCS:
            g = res['tables_gen'][K][f]
            line = f'K={K} {f:6s}: {skint.truncate(g, 2)}'
            if f in res['tables_id'][K]:
                line += f'   [identity route - generating route = {sp.simplify(res["tables_id"][K][f] - g)}]'
            print(line)
    for kk, v in res['C1_steps'].items():
        print(f'(C1) {kk}: {v}')
