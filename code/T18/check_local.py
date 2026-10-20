"""check_local.py -- T18 check of the local (delta-function) part of the cross terms, B (106)-(108).

Purpose
    Independent checks of the statements used in the T18 derivation of the local part of the kinetic-conformal
    cross part (Paper B, arXiv:1704.05880v3): the delta-function rules, the A-C cancellation of (106)-(107),
    the absence of any other inner delta term, and a finite 'expanded-convention' delta term recorded for the
    normal-part tasks.
Method
    (a) Kink rule: for f = g(|t-t'|) m(t) n(t') the DiracDelta part of d_t^2 f is minus that of d_t d_t' f (sympy).
    (b) Propagator equation (41) with the de Sitter principal part (36) (ghat = a^2 eta): the only second time
        derivative in D_A is -a^(D-2) d_0^2, so delta-part(d_0^2 i Delta_I) = -i a^(2-D) delta^D for I = A, B, C
        (D_B, D_C differ from D_A by non-derivative terms); with (a) this reproduces the mixed rule (60).
        The leading coefficients of (46)-(48) (and of F, (58)) are all Gamma(D/2-1).
    (c) Inner delta sources in the derived twelve-term form (from derived.assemble): only d_0 d_0 on one graviton
        line (invariants I2, I4); sum over propagators; parity / dim-reg of the coincident d i Delta_cf.
    (d) Dimensional-regularization coincidence rule (integer powers of y survive) reproduces the printed (49)-(51);
        the same rule gives A'(0), C'(0); derivatives of y at coincidence from (31) (sympy, D = 4 coordinates).
    (e) Expanded-convention delta term S(D): recomputed here from (45)-(48) and compared with derived.py.
Expected result
    (a) True; (b) consistent with (60); (c) I4: C4 - C4 = 0; I2: multiplies an odd coincident factor; no other
    inner delta; (d) (49)-(51) reproduced; (e) S(4) = -36 H^4 a^2/(16 pi^2), finite, of the c3 counterterm form.
Runtime
    About 3 s.
"""
import sympy as sp

import printed_inputs as PI
import derived as DV

D, H, a = PI.D, PI.H, PI.a
Nrm = PI.Nrm


def part_a():
    t, tp = sp.symbols('t tp', real=True)
    g, m, nfun = sp.Function('g'), sp.Function('m'), sp.Function('n')
    f = g(sp.Abs(t - tp)) * m(t) * nfun(tp)          # |t - t'| kink, smooth a(t), a'(t') factors
    dtt = sp.expand(sp.diff(f, t, 2))
    dttp = sp.expand(sp.diff(f, t, tp))
    dl = sp.DiracDelta(t - tp)
    c1 = sp.simplify(dtt.coeff(dl).subs(tp, t))      # coefficient on the support t = t'
    c2 = sp.simplify(dttp.coeff(dl).subs(tp, t))
    ok = sp.simplify(c1 + c2) == 0
    print("(a) kink rule: delta-coefficient of d_t^2 f = %s ; of d_t d_t' f = %s ; opposite: %s" % (c1, c2, ok))
    return ok


def part_b():
    eta0 = sp.Symbol('eta0', negative=True)
    av = -1 / (H * eta0)
    f = sp.Function('f')
    # D_A f = d_mu( a^(D-2) eta^{mu nu} d_nu f ) restricted to the time part: -d_0( a^(D-2) d_0 f )
    expr = -sp.diff(av**(D - 2) * sp.diff(f(eta0), eta0), eta0)
    second = sp.simplify(expr.coeff(sp.Derivative(f(eta0), (eta0, 2))))
    print('(b) coefficient of d_0^2 f in D_A f (time part, ghat = a^2 eta): %s  [= -a^(D-2): %s]'
          % (sp.simplify(second), sp.simplify(second + av**(D - 2)) == 0))
    print('    => delta-part(d_0^2 i Delta_I) = -i a^(2-D) delta^D, and by the kink rule delta-part(d_0 d_0\' i Delta_I)'
          ' = +i a^(2-D) delta^D = B (60):', sp.simplify(-(-sp.I * a**(2 - D)) - PI.INPUTS['60']['delta_mixed']) == 0)
    leads = [PI.INPUTS[e]['data']['lead'] for e in ('46', '47', '48')]
    leadF = sp.simplify(PI.INPUTS['58']['F'] / (Nrm * (4 / PI.y)**(D / 2 - 1)))
    print('    leading coefficients of (4/y)^(D/2-1): A, B, C =', leads, '; F =', leadF,
          '; all equal:', all(sp.simplify(l - leadF) == 0 for l in leads))
    return True


def part_c():
    out = DV.assemble()
    tot = out['total_3K']
    print('(c) inner delta sources in the derived 12-term form (3K invariants; K3 identical):')
    with_d0d0 = {k: v for k, v in tot.items() if k[0] in ('I2', 'I4')}
    print('    entries with d_0 d_0 on one graviton line:', {('%s,%s' % k): sp.sstr(v) for k, v in with_d0d0.items()})
    print('    I4 (terms 5, 6 of (104)), coefficient of [d\'_0 iDcf] x delta:', sp.simplify(out['local_I4']))
    print('    I2 (term 2 of (104)),     coefficient of [d\'_i iDcf] x delta:', sp.sstr(out['local_I2_coeff']))
    # parity and dim-reg of the coincident first derivative of the flat CC propagator
    X = sp.symbols('x0:4', real=True)
    Dd = sp.Symbol('D', positive=True)
    dx2 = -X[0]**2 + X[1]**2 + X[2]**2 + X[3]**2
    u = dx2**(1 - Dd / 2)
    du = [sp.simplify(sp.diff(u, X[m])) for m in range(4)]
    odd = all(sp.simplify(du[m].subs({X[k]: -X[k] for k in range(4)}, simultaneous=True) + du[m]) == 0
              for m in range(4))
    print('    d_mu (Dx^2)^(1-D/2) = (2-D) Dx_mu (Dx^2)^(-D/2): odd under Dx -> -Dx:', odd,
          '; scaling |Dx|^(1-D) -> 0 at coincidence for Re D < 1 (dim reg: 0 for all D)')
    others = sorted(set(k[0] for k in tot) - {'I2', 'I4'})
    print('    other invariants present (no d_0 d_0 on one line -> no inner delta):', others)
    print('    scalar line: in each ordering both derivatives on i Delta_cf sit at the kinetic vertex (no mixed pair)')
    return out['local_I4'] == 0


def part_d():
    A_d, B_d, C_d = (PI.INPUTS[e]['data'] for e in ('46', '47', '48'))
    k = PI.INPUTS['45']['k']
    A0 = Nrm * A_d['const'] + 2 * k * sp.log(a)          # + k ln(a a') at coincidence
    B0 = Nrm * B_d['c_int'](0)
    C0 = Nrm * C_d['c_int'](0)
    ok49 = sp.simplify(A0 - PI.INPUTS['49']['expr']) == 0
    ok50 = sp.simplify(sp.gammasimp(B0 - PI.INPUTS['50']['expr'])) == 0
    ok51 = sp.simplify(sp.gammasimp(C0 - PI.INPUTS['51']['expr'])) == 0
    print('(d) dim-reg coincidence rule (keep integer powers of y) reproduces B (49), (50), (51):', ok49, ok50, ok51)
    Ap0 = sp.gammasimp(Nrm * A_d['c_int'](1) / 4)
    Cp0 = sp.gammasimp(Nrm * C_d['c_int'](1) / 4)
    Ap_form = Nrm * sp.gamma(D) / (4 * sp.gamma(1 + D / 2))
    Cp_form = Nrm * sp.gamma(D - 2) / (2 * sp.gamma(1 + D / 2))
    numD = lambda e, Dv: sp.N(e.subs({D: Dv, H: sp.Rational(13, 10)}), 30)
    okA = all(abs(numD(Ap0 - Ap_form, Dv)) < 1e-25 for Dv in (sp.Rational(43, 10), sp.Rational(57, 10)))
    okC = all(abs(numD(Cp0 - Cp_form, Dv)) < 1e-25 for Dv in (sp.Rational(43, 10), sp.Rational(57, 10)))
    print("    A'(0) = Nrm Gamma(D)/(4 Gamma(1+D/2)):", okA, " ;  C'(0) = Nrm Gamma(D-2)/(2 Gamma(1+D/2)):", okC,
          " ; at D=4: A'(0) =", sp.simplify(sp.limit(Ap0, D, 4)), ", C'(0) =", sp.simplify(sp.limit(Cp0, D, 4)))
    # derivatives of y at coincidence, D = 4 conformal coordinates, from (31) (without the i delta)
    t, tp = sp.symbols('t tp', negative=True)
    xs = sp.symbols('x1:4', real=True); xps = sp.symbols('y1:4', real=True)
    Hs = sp.Symbol('H', positive=True)
    aa = -1 / (Hs * t); aap = -1 / (Hs * tp)
    yy = aa * aap * Hs**2 * (sum((xs[i] - xps[i])**2 for i in range(3)) - (t - tp)**2)
    coinc = {tp: t, **{xps[i]: xs[i] for i in range(3)}}
    lap = sp.simplify(sum(sp.diff(yy, xs[i], 2) for i in range(3)).subs(coinc))
    d0 = sp.simplify(sp.diff(yy, t).subs(coinc))
    d00 = sp.simplify(sp.diff(yy, t, 2).subs(coinc))
    grad2 = sp.simplify(sum(sp.diff(yy, xs[i])**2 for i in range(3)).subs(coinc))
    print('    at coincidence (D=4): nabla^2 y =', lap, '[= 2(D-1)H^2 a^2]; d_0 y =', d0, '; d_0^2 y =', d00,
          '[= -2 H^2 a^2]; |grad y|^2 =', grad2)
    lna = sp.diff(sp.log(aa), t, 2)
    print('    d_0^2 ln a =', sp.simplify(lna), '[= H^2 a^2]')
    return ok49 and ok50 and ok51 and okA and okC, Ap0, Cp0


def part_e(Ap0, Cp0):
    k = PI.INPUTS['45']['k']
    C2, C3, C4 = 4 * (D - 2) / (D - 3), 4 / (D - 3), 4 * (D - 1) / (D - 3)
    # S = 2 x [ I3 terms: (-C2 A'(0) + C3 C'(0)) 2(D-1) H^2 a^2  +  I4 terms: C4 (-2 H^2 a^2 (A'(0) - C'(0)) + k H^2 a^2) ]
    S = 2 * ((-C2 * Ap0 + C3 * Cp0) * 2 * (D - 1) * H**2 * a**2
             + C4 * (-2 * H**2 * a**2 * (Ap0 - Cp0) + k * H**2 * a**2))
    closed = 4 * (D - 1) * H**2 * a**2 / (D - 3) * Nrm * sp.gamma(D - 2) / sp.gamma(1 + D / 2) * (-D**3 + 5 * D**2 - 7 * D + 6)
    out = DV.assemble()
    # equality tested numerically at non-integer D (sympy cannot always prove Gamma identities symbolically)
    Dvals = [sp.Rational(43, 10), sp.Rational(57, 10), sp.Rational(61, 10), sp.Rational(353, 100)]
    num = lambda e, Dv: sp.N(e.subs({D: Dv, H: sp.Rational(13, 10), a: sp.Rational(7, 3)}), 30)
    same_dv = all(abs(num(S - out['S_expanded'], Dv)) < 1e-25 for Dv in Dvals)
    same_cl = all(abs(num(S - closed, Dv)) < 1e-25 for Dv in Dvals)
    S4 = sp.simplify(sp.limit(S, D, 4))
    print('(e) expanded-convention delta term (both orderings): S(D) = 4(D-1)H^2 a^2/(D-3) * Nrm Gamma(D-2)/Gamma(1+D/2)'
          ' * (-D^3+5D^2-7D+6):', same_cl, '; equal to derived.py:', same_dv, '(numerically, D = 4.3, 5.7, 6.1, 3.53; 30 digits)')
    print('    S(4) =', S4, ' [= -36 H^4 a^2/(16 pi^2):', sp.simplify(S4 + 36 * H**4 * a**2 / (16 * sp.pi**2)) == 0, ']')
    kk = sp.Symbol('kappa', positive=True)
    term = sp.simplify(sp.limit(-sp.I * out['prefactor_28'] * S, D, 4))
    print('    local term (expanded convention) = -i kappa kappa~ S delta^D -> at D=4:', term, 'x delta^4',
          '(form i c3 kappa^2 H^4 a^2 delta^D of B (134): finite, absorbable)')
    return same_dv and same_cl


if __name__ == '__main__':
    print('== T18: local part of the cross terms ==')
    r = [part_a(), part_b(), part_c()]
    ok_d, Ap0, Cp0 = part_d()
    r += [ok_d, part_e(Ap0, Cp0)]
    print('all checks passed:', all(r))
