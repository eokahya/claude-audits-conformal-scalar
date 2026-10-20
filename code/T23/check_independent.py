"""check_independent.py -- independent operator-on-delta evaluation for T23 (no use of (148)-(150)).

Purpose
    Recompute the local part of X f_X for the ten kinetic operators of Paper B (90)-(100) as a
    distribution acting on a test function, and decompose it into the structures
        a^2 Box^2, H^2 a^2 Box, H^4 a^2, H^2 Lap, H a d0 Box, H^3 a d0, Lap Box, H a^-1 Lap d0  (on delta^D).
    Compare with derived.py (identity route through (148)-(150)), for the printed Totals (step check) and
    for the corrected Totals of T17 (sequential pass).

Method
    * Explicit conformal coordinates: a = -1/(H t), Box f = -a^-2 f_tt - (D-2) H a^-1 f_t + a^-2 Lap f (55),
      D symbolic, Lap = d_x1^2 + d_x2^2 (only Lap appears, so two spatial coordinates suffice).
    * The local part of the divergent Total is formed directly from the printed (145), (146):
          N [ t1 K (8/(D-2) Box/H^2 - 8) + t2 K 16(D-2) ] (a^-D delta^D),
      N = H^{2D-4} pi^-D Gamma(D/2-1)^2, K = i H^-D pi^{D/2}/((D-4)(D-3)Gamma(D/2)4^{D/2}), and divided by
      U = i H^{D-4}Gamma(D/2)/((4pi)^{D/2}(D-4)(D-3)) at the end (no P,Q shortcut).
    * An operator piece c a^p O a'^m acting on F(x) delta(x-x') and integrated against phi(x') gives
      c a^p O_x[ F(x) a(x)^m phi(x) ]: the delta sets a(x') = a(x) only after the x' integral.
    * The result, a differential expression in phi, is matched to a generic combination of the eight
      structures acting on phi (coefficients of every derivative of phi must vanish).
    The totals, operator pieces and local coefficients are re-typed here from the paper (pp. 12, 20, 32-36),
    independently of printed_inputs.py / kinlib.py (cross-checked against printed_inputs at the end).

Expected result: every row agrees with derived.py ("agree: True"), zero remainder, ALL AGREE: True, for
both input sets.
Runtime: about 2.5 min.
"""
import sympy as sp

D = sp.Symbol('D')
H = sp.Symbol('H', positive=True)
t = sp.Symbol('t', negative=True)
x1, x2 = sp.symbols('x1 x2', real=True)
a = -1/(H*t)
phi = sp.Function('phi')(t, x1, x2)

def lap(f):
    return sp.diff(f, x1, 2) + sp.diff(f, x2, 2)

def box(f):
    return -sp.diff(f, t, 2)/a**2 - (D - 2)*H/a*sp.diff(f, t) + lap(f)/a**2

# --- re-typed inputs (Paper B arXiv v3) ---
Nt = H**(2*D - 4)*sp.pi**(-D)*sp.gamma(D/2 - 1)**2
Kt = sp.I*H**(-D)*sp.pi**(D/2)/((D - 4)*(D - 3)*sp.gamma(D/2)*4**(D/2))
Ut = sp.I*H**(D - 4)*sp.gamma(D/2)/((4*sp.pi)**(D/2)*(D - 4)*(D - 3))
TOT = {   # (coefficient of N (1/y)^{D-1}, coefficient of N (1/y)^{D-2})  Tables XI-XX
    'alpha': (0, -D/(64*(D - 1))),
    'beta2': (D*(D - 2)**2/(64*(D - 1)), -(D - 2)*(D**2 - 4*D - 4)/512),
    'gamma1': ((D - 4)/(8*(D - 1)), (D - 2)*(D**5 - 9*D**4 + 16*D**3 + 84*D**2 - 136*D + 32)/(1024*(D - 1))),
    'gamma2': (-D*(D - 2)**2/32, -(D - 2)**2*(D**2 - 17*D + 12)/256),
    'gamma3': ((D + 2)*(D - 2)**2/64, -(D - 2)**2*(2*D**3 - 8*D**2 + 9*D + 14)/256),
    'delta': (0, D/(128*(D - 1))),
    'eps1': (-D*(D - 2)**2/(32*(D - 1)), -(D - 2)*(D**3 - 16*D + 16)/(256*(D - 1))),
    'eps2': (0, -(D - 2)*(2*D**2 - 7*D + 4)/(128*(D - 1))),
    'eps3': (-(D - 2)**2/64, 0),
    'zeta': (0, 0),
}
TOT_CORR = {   # T17 corrected Totals (sequential pass), re-typed from T17 corrected output (1)
    'alpha': (0, -D/(64*(D - 1))),
    'beta2': (D*(D - 2)**2/(64*(D - 1)), (D - 2)*(D**3 - 6*D**2 - 4*D + 12)/(512*(D - 1))),
    'gamma1': (D*(D - 2)**3*(3*D - 2)/(128*(D - 1)), (D - 2)**2*(3*D**4 - 43*D**3 + 48*D**2 + 20*D - 24)/(1024*(D - 1))),
    'gamma2': (-D*(D - 2)**2/64, -(D - 2)**2*(D**3 - 6*D**2 - 4*D + 12)/(512*(D - 1))),
    'gamma3': (D*(D - 2)**2/64, 0),
    'delta': (0, D/(128*(D - 1))),
    'eps1': (-D*(D - 2)**2/(32*(D - 1)), -(D - 2)*(D**3 - D**2 - 14*D + 16)/(256*(D - 1))),
    'eps2': (0, -(D - 2)**2*(5*D - 2)/(256*(D - 1))),
    'eps3': (0, (D - 2)**2*(2*D - 1)/(128*(D - 1))),
    'zeta': (0, 0),
}
# operator kernels O (with their H powers); pieces (c, p, m, O) mean  c a^p O a'^m  (see RAW below)
O_BB = lambda g: box(box(g))
O_B = lambda g: H**2*box(g)
O_1 = lambda g: H**4*g
O_LB = lambda g: lap(box(g))
O_L = lambda g: H**2*lap(g)
O_LL = lambda g: lap(lap(g))
h = D/2
STRUCT = {
    'B2': lambda f: a**2*box(box(f)), 'HB': lambda f: H**2*a**2*box(f), 'H4': lambda f: H**4*a**2*f,
    'L': lambda f: H**2*lap(f), 'dB': lambda f: H*a*sp.diff(box(f), t), 'H3d': lambda f: H**3*a*sp.diff(f, t),
    'LB': lambda f: lap(box(f)), 'Ld': lambda f: H/a*sp.diff(lap(f), t),
    'B3': lambda f: box(box(box(f)))/H**2, 'LBB': lambda f: lap(box(box(f)))/H**2, 'LL': lambda f: lap(lap(f)),
}

def clean(e):
    return sp.expand(sp.powsimp(sp.expand(e), force=True))

def local_action(X, totals=None):
    """X acting on the local part of f_X, integrated against phi(x'), in units U."""
    t1, t2 = (totals or TOT)[X]
    pre = sp.simplify(sp.gammasimp(Nt*Kt/Ut))          # N K / U  (expected 4/(D-2)^2)
    tot = 0
    for c_, p_, m_, op_ in RAW[X]:
        g = a**(m_ - D)*phi                             # a'^m a^-D delta integrated against phi
        inner = t1*(8/(D - 2)*box(g)/H**2 - 8*g) + 16*(D - 2)*t2*g   # (146), (145) local parts / (N K)
        tot += c_*a**p_*op_(inner)
    return clean(pre*tot), pre

RAW = {   # (c, p, m, O) pieces of (90)-(100): c a^p O a'^m, all scale factors to the left of O
    'alpha': [(1, h + 1, h + 1, O_BB)],
    'beta2': [(1, h + 2, h, O_B), (1, h, h + 2, O_B)],
    'gamma1': [(1, h + 1, h + 1, O_1)],
    'gamma2': [(1, h + 2, h, O_1), (1, h, h + 2, O_1)],
    'gamma3': [(1, h + 2, h, O_1), (2, h + 1, h + 1, O_1), (1, h, h + 2, O_1)],
    'delta': [(1, h + 1, h - 1, O_LB), (1, h - 1, h + 1, O_LB)],
    'eps1': [(1, h, h, O_L)],
    'eps2': [(1, h + 1, h - 1, O_L), (1, h - 1, h + 1, O_L)],
    'eps3': [(1, h + 1, h - 1, O_L), (2, h, h, O_L), (1, h - 1, h + 1, O_L)],
    'zeta': [(1, h - 1, h - 1, O_LL)],
}

def decompose(expr):
    keys = list(STRUCT)
    cs = sp.symbols('c0:%d' % len(keys))
    ans = sum(c*STRUCT[k](phi) for c, k in zip(cs, keys))
    rest = clean(expr - ans)
    derivs = sorted(rest.atoms(sp.Derivative), key=lambda d: -len(d.variables)) + [phi]
    eqs = []
    for dv in derivs:
        co = rest.coeff(dv)
        eqs.append(sp.simplify(co))
        rest = clean(rest - co*dv)
    sol = sp.solve(eqs, cs, dict=True)
    assert len(sol) == 1
    return {k: sp.factor(sp.simplify(sol[0].get(c, 0))) for c, k in zip(cs, keys)}, sp.simplify(rest)

if __name__ == '__main__':
    from derived import assemble, PRINTED_INPUTS, CORRECTED_INPUTS
    import printed_inputs as PI
    import corrected_inputs as CI
    # cross-check of the re-typed totals against printed_inputs.py / corrected_inputs.py
    ok_in = all(sp.simplify(TOT[X][0] - PI.TOTALS[X][0]) == 0 and sp.simplify(TOT[X][1] - PI.TOTALS[X][1]) == 0 for X in TOT)
    ok_ic = all(sp.simplify(TOT_CORR[X][0] - CI.TOTALS_T17[X][0]) == 0 and sp.simplify(TOT_CORR[X][1] - CI.TOTALS_T17[X][1]) == 0
                for X in TOT_CORR)
    print('re-typed printed totals identical to printed_inputs.py:', ok_in)
    print('re-typed corrected totals identical to corrected_inputs.py:', ok_ic)
    allok = ok_in and ok_ic
    for label, tots, inp in (('PRINTED Totals', TOT, PRINTED_INPUTS), ('CORRECTED Totals (T17)', TOT_CORR, CORRECTED_INPUTS)):
        print('=== ' + label + ' ===')
        R = assemble(inp)
        for X in tots:
            e, pre = local_action(X, tots)
            if e == 0:
                dec, rest = {}, 0
            else:
                dec, rest = decompose(e)
            dec = {k: v for k, v in dec.items() if v != 0}
            ref = R['rows'][X]
            agree = (rest == 0) and set(dec) == set(ref) and all(sp.simplify(dec[k] - ref[k]) == 0 for k in dec)
            allok &= agree
            print(f'{X:7s} agree: {agree}  remainder: {rest}  (N K/U = {pre})')
            for k, v in dec.items():
                print(f'          {k:4s} {v}')
    print('ALL AGREE:', allok)
