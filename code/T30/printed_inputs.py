"""printed_inputs.py -- printed inputs and printed targets of task T30, as sympy objects.

Paper C = Boran, Kahya, Park, arXiv:1708.01831v3 (= Phys. Rev. D 96, 105003), read from
170-300 dpi renders of pp. 3-8, 10-14.  (The Erratum PRD 98, 029903 does not touch any
equation or table used here.)

Task T30: identities (45)-(48), SK differences (49)-(53), simplification (54),
generic source term (55), key-integral Tables IV-VII and Appendix C (C1)-(C3).

INPUTS           equations the derivation may use (with source).
PRINTED_TARGETS  printed values that are compared with; NEVER used in the derivation.

Units: H = 1 unless H appears explicitly; La stands for ln(a).
Run `python3 printed_inputs.py` to print everything.
"""
import sympy as sp

a, La, H, k = sp.symbols('a L_a H k', positive=True)
eta, etap, delta = sp.symbols('eta etap delta', real=True)
pi = sp.pi

# ----------------------------------------------------------------------------- inputs
INPUTS = {
    'C12': dict(src='C (12), p. 3',
                expr="Lap = d_i d_i ;  Box = a^-2 [ -d_0^2 - 2 a H d_0 + Lap ]",
                box_friction=sp.Integer(2)),        # coefficient of a H d_0 in a^2 Box
    'C13': dict(src='C (13), p. 3',
                expr="y(x;x') = a(eta) a(eta') H^2 { |x-x'|^2 - (|eta-eta'| - i delta)^2 }"),
    'C2': dict(src='C (2), p. 2', expr="a = -1/(H eta)"),
    'C15': dict(src='C (15), p. 3 (argument misprinted (x;x))',
                expr="y_{++} = H^2 a a' [ |x-x'|^2 - (|eta-eta'| - i delta)^2 ]"),
    'C16': dict(src='C (16), p. 3 (argument misprinted (x;x))',
                expr="y_{+-} = H^2 a a' [ |x-x'|^2 - (eta-eta' + i delta)^2 ]"),
    'C20': dict(src='C (20), p. 4',
                expr="SK equation with M^2_{++} + M^2_{+-}, int_{eta_i}^0 d eta' int d^3x', eta_i = -1/H",
                a_init=sp.Integer(1)),               # a(eta_i) = 1
    'C23': dict(src='C (23), p. 4', expr="u0(eta,k) = exp(-i k eta)/sqrt(2k)  ->  u0(0,k) = 1/sqrt(2k)"),
    'C27rhs': dict(src='C (27), p. 5 (right-hand side only)',
                   expr="-(1/a^2) int d eta' u0(eta',k) int d^3x' M1^2(x;x') exp(i k.(x'-x))"),
    'C43': dict(src='C (43), p. 6',
                expr="-i M^2_ren = i kappa^2 a^2 (...) delta^4 + Table I + Table II + Table III + ..."),
    'C54': dict(src='C (54), p. 7 (adopted simplification, taken as given)',
                expr="u0(eta',k) exp(i k.(x'-x)) -> u0(0,k)"),
    'TabI_III_headers': dict(src='C Tables I-III, pp. 10-11, and the sentence above Table I',
                             expr="Coeff. of kappa~^2 H^4/(4pi)^4 (I), kappa^2 H^4/(4pi)^4 (II), "
                                  "kappa~~^2 H^4/(4pi)^4 (III); kappa~^2 = ((D-2)/(8(D-1)))^2 kappa^2, "
                                  "kappa~~^2 = (D-2)/(8(D-1)) kappa^2",
                             ext_ops=["(aa')^3 Box^3/H^2", "(aa')^3 Box^2", "(aa')^3 H^2 Box", "(aa')^3 H^4",
                                      "(aa')^2(a^2+a'^2) Box^3/H^2", "(aa')^2(a^2+a'^2) Box^2",
                                      "(aa')^2(a^2+a'^2) H^2 Box", "(aa')^2(a^2+a'^2) H^4",
                                      "(aa')^2 H^2 Lap", "(aa')^2 Lap Box", "(aa')(a^2+a'^2) H^2 Lap",
                                      "(aa')(a^2+a'^2) Lap Box", "(aa') Lap^2"]),
}

# ----------------------------------------------------------------------------- printed targets
# Eqs. (45)-(53), as printed (strings: they are compared by derivation, not used)
PRINTED_EQS = {
    'C45': "4/y = Box/H^2 { ln(y/4) } + 3",
    'C46': "(4/y) ln(y/4) = Box/H^2 { (1/2) ln^2(y/4) - ln(y/4) } + 3 ln(y/4) - 2",
    'C47': "Box/H^2 -> -[ a^2 d_a^2 + 4 a d_a + k^2/(a^2 H^2) ]",
    'C48': "Lap -> -k^2",
    'C49': "ln(y++/4) - ln(y+-/4) = 2 pi i theta(Deta - Dx)",
    'C50': "ln^2(y++/4) - ln^2(y+-/4) = 4 pi i theta(Deta - Dx) ln( (1/4) H^2 a a' (Deta^2 - Dx^2) )",
    'C51': "y_{+-} -> -(1/4) H^2 a a' (Deta^2 - Dx^2)",
    'C52': "int d^3x' theta(Deta-Dx) F((1/4)H^2aa'(Deta^2-Dx^2)) e^{ik.(x'-x)} "
           "= 4 pi theta(Deta) int_0^Deta dr r^2 F((1/4)H^2aa'(Deta^2-r^2)) sin(k Dx)/(k Dx)",
    'C53': "= 4 pi theta(Deta) Deta^3 int_0^1 dz z^2 F( aa'(1/a'-1/a)^2 (1-z^2)/4 ) sin(k Deta z)/(k Deta z)",
    'C55': "-u0(0,k) i H^8 a^(4-K)/(4pi)^4 (Box/H^2)^N int_{eta_i}^0 d eta' a'^K int d^3x' "
           "{ f(y++/4) - f(y+-/4) },  K = 1..4,  f = 1/x, ln x/x, ln x, ln^2 x",
}

# Numerical value of the (45)/(46) constants, as printed (for the comparison table)
PRINTED_IDENTITY_CONSTANTS = {'C45_const': sp.Integer(3), 'C46_lin': sp.Integer(3), 'C46_const': sp.Integer(-2)}
# (47) printed coefficients of a^2 d_a^2, a d_a and k^2/(a^2H^2) inside -[...]
PRINTED_C47 = {'a2d2': sp.Integer(1), 'ad': sp.Integer(4), 'k2': sp.Integer(1)}

# Tables IV-VII:  S_K[f] = -(i H^4/16 pi^2) int d^4x' a'^K { f(y++/4) - f(y+-/4) }  (header of each table)
L = La
PRINTED_TABLES = {
    1: {'1/x':   (-1/(2*a), '1/a^2'),
        'lnx/x': (-L/(2*a) + sp.Rational(5, 4)/a, 'ln a/a^2'),
        'lnx':   (-1/(4*a) + sp.Rational(1, 18), '1/a^2'),
        'ln2x':  (L/9 - sp.Rational(1, 3) - L/(2*a) + sp.Rational(5, 4)/a, '1/a^2')},
    2: {'1/x':   (-1/a, '1/a^2'),
        'lnx/x': (-L/a + 3/a, 'ln a/a^2'),
        'lnx':   (sp.Rational(1, 12) - 1/(2*a), '1/a^2'),
        'ln2x':  (L/6 - sp.Rational(19, 36) - L/a + 3/a, 'ln a/a^2')},
    3: {'1/x':   (-L/a + 1/a, '1/a^2'),
        'lnx/x': (-L**2/(2*a) + 2*L/a - 3/a + pi**2/(3*a), 'ln a/a^2'),
        'lnx':   (sp.Rational(1, 6) - L/(2*a) + 1/(4*a), '1/a^2'),
        'ln2x':  (L/3 - sp.Rational(11, 9) - L**2/(2*a) + 2*L/a - sp.Rational(9, 4)/a + pi**2/(3*a), 'ln a/a^2')},
    4: {'1/x':   (-sp.Rational(1, 2), '1/a'),
        'lnx/x': (sp.Rational(3, 4), '1/a'),
        'lnx':   (L/6 - sp.Rational(11, 36), '1/a'),
        'ln2x':  (L**2/6 - sp.Rational(8, 9)*L + sp.Rational(7, 4) - pi**2/9, 'ln a/a')},
}
TABLE_SRC = {1: 'C Table IV, p. 12', 2: 'C Table V, p. 12', 3: 'C Table VI, p. 12', 4: 'C Table VII, p. 13'}
# order through which each table is printed (keep a^n with n >= -KEEP)
KEEP = {1: 1, 2: 1, 3: 1, 4: 0}

# KW08 (Kahya-Woodard, PRD 77, 084012) Tables 2 (K=3) and 3 (K=4), as retyped and verified in the prior audit
# (claude-audits-quantum-gravity/code/09_schwinger_keldysh/tables234.py, 'paper' dictionary).
KW08_TABLES = {
    3: {'1/x': -L/a + 1/a,
        'lnx/x': -L**2/(2*a) + 2*L/a - 3/a + pi**2/(3*a),
        'lnx': sp.Rational(1, 6) - L/(2*a) + 1/(4*a),
        'ln2x': L/3 - sp.Rational(11, 9) - L**2/(2*a) + 2*L/a - sp.Rational(9, 4)/a + pi**2/(3*a)},
    4: {'1/x': -sp.Rational(1, 2),
        'lnx/x': sp.Rational(3, 4),
        'lnx': L/6 - sp.Rational(11, 36),
        'ln2x': L**2/6 - sp.Rational(8, 9)*L + sp.Rational(7, 4) - pi**2/9}}

# Appendix C, p. 13-14
PRINTED_APPC = {
    'C1_step45_pref': 8*pi**2*sp.I,                   # 8 pi^2 i Box/H^2 int d eta' a'^3 Deta^3 int dz z^2
    'C1_step6_pref': 8*pi**2*sp.I/(3*H**4),           # (8 pi^2 i/3H^4) Box/H^2 int_1^a da' a' (1/a'-1/a)^3
    'C1_step6_integrand_power': 1,                    # a'^1
    'C1_result': 16*pi**2*sp.I/H**4*(-L/a + 1/a),     # + O(1/a^2)
    'C2_result': 16*pi**2*sp.I/H**4*(-L**2/(2*a) + 2*L/a - 3/a + pi**2/(3*a)),   # + O(ln a/a^2)
    'C3': (sp.Sum(1/sp.Symbol('n')**2, (sp.Symbol('n'), 1, sp.oo)), pi**2/6),
}
APPC_SRC = 'C Appendix C, pp. 13-14'


if __name__ == '__main__':
    print('INPUTS')
    for kk, v in INPUTS.items():
        print(f'  {kk:18s} [{v["src"]}]  {v["expr"]}')
    print('\nPRINTED EQUATIONS (targets)')
    for kk, v in PRINTED_EQS.items():
        print(f'  {kk}: {v}')
    print('\nPRINTED TABLES IV-VII (targets)')
    for K, rows in PRINTED_TABLES.items():
        print(f'  K={K} [{TABLE_SRC[K]}]')
        for f, (val, rem) in rows.items():
            print(f'     {f:6s}: {val}   + O({rem})')
    print('\nAPPENDIX C (targets)')
    for kk, v in PRINTED_APPC.items():
        print(f'  {kk}: {v}')
