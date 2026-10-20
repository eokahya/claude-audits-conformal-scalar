"""
derived.py -- T07 derived decompositions of
      F(y) nabla^2 (d0^2 + d0'^2) A(y)     (Paper A, Table VII)
      F(y) nabla^2 d0 d0' B(y)             (Paper A, Table VIII)
into the external operators (A.80)-(A.90), recomputed from an inputs dictionary.

assemble(inputs) carries out the derivation of the notes (chapter T07) step by step:
  1. (A.74) with (rho sig alp bet) = (0 0 j' j') [+ mirror (j j 0' 0')] for Table VII and
     with (0 j 0' j') [overall sign -1, since nabla^2 = -d_j d'_j] for Table VIII.
     The contracted y-structures (H = 1, p = a a', sigma = a^2 + a'^2,
     u = H^2 a a' |Dx|^2 = y + (a-a')^2/(a a')) are derived in the notes, Sec. T07.2,
     from (A.33), (A.76).  They are hard-coded below as polynomials in a, a', y, u.
  2. The leading term d d d' d' I^4[F A''''] is rewritten with (A.62) [Table VII], and with
     d0 d0' = (1/2)[(d0+d0')^2 - d0^2 - d0'^2] and (A.62) [Table VIII]; the resulting
     eps2 acting on G' is traded for eps1, zeta with sigma = a a'(u - y + 2) and (A.79).
  3. The multiplicative remainder is symmetrised, split into p^2 [gamma1] and p sigma [gamma2]
     parts, u-terms are converted with (A.79) into gamma + eps terms; part of the
     u-free p sigma terms is converted with p sigma = p^2 (u - y + 2) (convention 'keep').
inputs keys: see printed_inputs.PRINTED_INPUTS, plus optional 'keep' = {'VII': rule, 'VIII': rule}
with rule in {'top', 'none', 'all'} (default VII: 'top', VIII: 'none'; this convention only
moves terms between gamma1/gamma2/eps1 and does not change the sum over operators).

Returns {'VII': {op: row}, 'VIII': {op: row}, 'record': {...}} where row(ctx) -> sympy expr.
Run directly: prints the intermediate polynomials (calculation record).  Runtime < 5 s.
"""
import sympy as sp
from common import a, b, y, D, I, d

u = sp.Symbol('u')
ex = lambda e: e if hasattr(e, 'terms') else sp.expand(e, power_exp=False)
R = sp.Rational
OPS = ['gamma1', 'gamma2', 'delta', 'eps1', 'eps2', 'eps3', 'zeta']


def _sym_split(poly):
    """degree-4 symmetric poly in a,b -> (c_pp, c_ps) with poly = c_pp p^2 + c_ps p sigma."""
    P = sp.Poly(sp.expand(poly), a, b)
    c = {m: sp.expand(P.coeff_monomial(a**m[0] * b**m[1])) for m in [(4, 0), (3, 1), (2, 2), (1, 3), (0, 4)]}
    tot = sum(c[m] * a**m[0] * b**m[1] for m in c)
    assert sp.expand(tot - sp.expand(poly)) == 0, 'not homogeneous of degree 4'
    assert sp.expand(c[(4, 0)] - c[(0, 4)]) == 0 and sp.expand(c[(3, 1)] - c[(1, 3)]) == 0, 'not symmetric'
    assert c[(4, 0)] == 0, 'sigma^2 structure present in remainder'
    return sp.expand(c[(2, 2)]), sp.expand(c[(3, 1)])


def _keep(expr, rule):
    if rule == 'none':
        return sp.Integer(0)
    if rule == 'all':
        return expr
    Pl = sp.Poly(expr, y)
    if Pl.is_zero:
        return sp.Integer(0)
    n = Pl.degree()
    return sp.expand(Pl.coeff_monomial(y**n) * y**n)


def assemble(inputs):
    Dv = inputs.get('D', D)
    c62 = inputs['eq62_c']
    L = inputs['eq74_lead']
    cJ, cK2, cK3 = inputs['eq74_J1'], inputs['eq74_K2'], inputs['eq74_K3']
    w2, w3 = inputs['eq74_w2'], inputs['eq74_w3']
    r1, r2 = inputs['eq79']
    keep = inputs.get('keep', {'VII': 'top', 'VIII': 'none'})

    # atoms (functions of y) as callables of a ctx
    def J1(c):
        Fp = d(c.F)
        return cJ[0]*I(Fp*d(c.A, 1)) + cJ[1]*I(Fp*d(c.A, 2), 2) + cJ[2]*I(Fp*d(c.A, 3), 3)

    def K2(c):
        Fp = d(c.F)
        return cK2[0]*I(Fp*d(c.A, 2)) + cK2[1]*I(Fp*d(c.A, 3), 2)

    def K3(c):
        Fp = d(c.F)
        return cK3[0]*I(Fp*d(c.A, 3))

    def G(c):
        return L*I(c.F*d(c.A, 4), 4)

    atoms = {'J1': J1, 'K2': K2, 'K3': K3}

    # ---------------- step 1: contracted (A.74) structures ----------------
    y0, y0p = a*(y-2) + 2*b, b*(y-2) + 2*a
    y00p = a*b*(y-2) + 2*(a**2 + b**2)
    # Table VII, first half (rho sig alp bet) = (0 0 j' j'), H = 1
    T4_7 = 4*(Dv-1)*a**3*b
    S_7 = [2*(Dv-1)*a**2*b*y0, 8*a**3*b*u, 4*(Dv-1)*a**2*b*(a*(y-2)+b), 4*a**3*b*u]
    R_7 = [4*a**2*b*u*y0, 2*(Dv-1)*a*b*y0**2, 8*a**2*b*u*(a*(y-2)+b)]
    P1 = {'J1': T4_7, 'K2': sum(w*s for w, s in zip(w2, S_7)), 'K3': sum(w*s for w, s in zip(w3, R_7))}
    sw = {a: b, b: a}
    P7 = {k: sp.expand(v + v.subs(sw, simultaneous=True)) for k, v in P1.items()}
    # Table VIII (rho sig alp bet) = (0 j 0' j'), overall sign -1
    p_ = a*b
    T4_8 = -2*(Dv-1)*p_**2
    S_8 = [R(1, 2)*(-2*(Dv-1)*a*b**2*y0 - 4*p_**2*u), R(1, 2)*(-2*(Dv-1)*a**2*b*y0p - 4*p_**2*u),
           -4*p_**2*u, R(1, 2)*(-2*(Dv-1)*p_*y00p - 4*p_**2*u)]
    R_8 = [R(1, 4)*(-4*p_*u*(b*y0 + a*y0p) - 2*(Dv-1)*p_*y0*y0p - 4*p_*u*y00p),
           -4*p_*u*b*y0, -4*p_*u*a*y0p]
    P8 = {'J1': -T4_8, 'K2': -sum(w*s for w, s in zip(w2, S_8)), 'K3': -sum(w*s for w, s in zip(w3, R_8))}
    P8 = {k: sp.expand(v) for k, v in P8.items()}

    record = {'P7': P7, 'P8': P8}

    def reduce_remainder(P, rule, tag):
        coeffs = {}
        for X, poly in P.items():
            poly = sp.expand(poly)
            Pu = sp.Poly(poly, u)
            assert Pu.degree() <= 1
            P1u = Pu.coeff_monomial(u)
            P0u = Pu.coeff_monomial(1)
            al, be = _sym_split(P1u) if P1u != 0 else (0, 0)
            ga, et = _sym_split(P0u) if P0u != 0 else (0, 0)
            kp = _keep(sp.expand(et), rule)
            cv = sp.expand(et - kp)
            coeffs[X] = dict(alpha=al, beta=be, gamma=ga, eta=et, keep=kp, conv=cv)
        record['coeffs_' + tag] = coeffs

        def g1(c):
            out = 0
            for X, cf in coeffs.items():
                f = atoms[X](c)
                out += (cf['gamma'] + cf['conv']*(2 - y))*f + r1*I(ex((cf['alpha'] + cf['conv'])*f))
            return out

        def g2(c):
            out = 0
            for X, cf in coeffs.items():
                f = atoms[X](c)
                out += cf['keep']*f + r1*I(ex(cf['beta']*f))
            return out

        def e1(c):
            return sum(r2*I(ex((cf['alpha'] + cf['conv'])*atoms[X](c)), 2) for X, cf in coeffs.items())

        def e2(c):
            return sum(r2*I(ex(cf['beta']*atoms[X](c)), 2) for X, cf in coeffs.items())
        return {'gamma1': g1, 'gamma2': g2, 'eps1': e1, 'eps2': e2}

    rem7 = reduce_remainder(P7, keep['VII'], 'VII')
    rem8 = reduce_remainder(P8, keep['VIII'], 'VIII')

    # ---------------- step 2: leading terms ----------------
    lead7 = {
        'delta': lambda c: -G(c),
        'zeta': lambda c: 2*G(c) + 2*c62*r2*I(G(c)),
        'eps1': lambda c: 2*c62*r1*G(c),
        'eps3': lambda c: -c62*y*d(G(c)),
    }
    lead8 = {
        'delta': lambda c: R(1, 2)*G(c),
        'zeta': lambda c: -G(c) - c62*r2*I(G(c)),
        'eps1': lambda c: -c62*r1*G(c),
        'eps2': lambda c: R(1, 2)*y*d(G(c)),
        'eps3': lambda c: R(1, 2)*(y**2*d(G(c), 2) + y*d(G(c))) + R(1, 2)*c62*y*d(G(c)),
    }

    def combine(lead, rem):
        rows = {}
        for op in OPS:
            fs = [f for f in (lead.get(op), rem.get(op)) if f is not None]
            rows[op] = (lambda fs_: (lambda c: sum(f(c) for f in fs_)))(fs)
        return rows

    return {'VII': combine(lead7, rem7), 'VIII': combine(lead8, rem8), 'record': record}


def corrected_outputs():
    """Final corrected T07 results for later tasks (sequential pass).
    No ledger entry changes a T07 input, so assemble(corrected_inputs()) equals
    assemble(PRINTED_INPUTS).  Rows are callables row(ctx) -> expr (see common.Ctx);
    for Table VIII read ctx.A as B (for the (3c) component read A -> C in Table VII)."""
    from printed_inputs import corrected_inputs
    out = assemble(corrected_inputs())
    return {
        'table_VII': out['VII'],
        'table_VIII': out['VIII'],
        'table_VII_printed_corrected': "printed Table VII with the eps1 term "
                                       "+4(D-1)(I^3[F'A'']+I^4[F'A''']) -> -4(D-1)(I^3[F'A'']+I^4[F'A'''])",
        'table_VIII_title': "F(y) nabla^2 d0 d0' B(y)  (printed: nabla^2(d0 d0'^2))",
        'residual_printed_VII': "sum_X X[f_X^printed] - F nabla^2(d0^2+d0'^2)A = eps1[8(D-1)(I^3[F'A'']+I^4[F'A'''])]",
        'table_XVI_leading': {
            'printed_total_reproduced_with': 'misprinted Table VII eps1 row (propagation_xvi.py, exact in D)',
            'corrected_(1/y)^(D-2)': '(D^4-12D^3+4D^2+24D-32)/(64(D^2-1)) U',
            'printed_(1/y)^(D-2)': '(D^4+12D^3-24D^2-20D+16)/(64(D^2-1)) U',
            'shift': '-(2D-3)(3D+4)/(16(D+1)) U = (C3a+C3c) x [-(D-2)(3D+4)/(32(D+1))] U',
            'U': 'H^(2D-4) pi^(-D) Gamma(D/2-1)^2',
        },
        'table_II_H2lap_column': {
            'map': 'Table II eps1 entry = 64/(D-2) x (1/y)^(D-2) coefficient of the XVI Total (via (A.112); calibrated on the print)',
            'eps1_printed': '(D^4+12D^3-24D^2-20D+16)/((D-2)(D^2-1))  (96/5 at D=4)',
            'eps1_corrected': '(D^4-12D^3+4D^2+24D-32)/((D-2)(D^2-1))  (-64/5 at D=4)',
            'total_printed': '(3D^5-3D^4-34D^3+96D^2+112D-192)/((D-2)^2(D^2-1))  (32 at D=4)',
            'total_corrected': '3(D-4)(D^4-5D^3-6D^2+4D+8)/((D-2)^2(D^2-1))  (0 at D=4: no d4 pole; finite -34/5 after the header 1/(D-4))',
            'caveat': 'assumes the other entries of the column are right (owner T11)',
        },
    }


if __name__ == '__main__':
    from printed_inputs import PRINTED_INPUTS
    out = assemble(PRINTED_INPUTS)
    rec = out['record']
    for tab in ['VII', 'VIII']:
        print('=== Table %s: symmetrised remainder coefficients (H = 1) ===' % tab)
        for X, cf in rec['coeffs_' + tab].items():
            print('  atom %s:' % X)
            for k in ['alpha', 'beta', 'gamma', 'eta', 'keep', 'conv']:
                print('     %-6s = %s' % (k, sp.factor(cf[k])))
    print('Legend: remainder = sum_X [u(alpha p^2 + beta p sigma) + gamma p^2 + eta p sigma] X,')
    print('        eta = keep + conv, conv part rewritten with p sigma = p^2 (u - y + 2).')
    # sequential pass: corrected inputs (no ledger entry changes a T07 input)
    from printed_inputs import corrected_inputs
    from common import Ctx, GP, p, q
    c = Ctx(GP.power(p), GP.power(q))
    oc = assemble(corrected_inputs())
    same = all((out[t][op](c) - oc[t][op](c)).is_zero() for t in ['VII', 'VIII'] for op in OPS)
    print('Sequential pass: assemble(CORRECTED_INPUTS) == assemble(PRINTED_INPUTS) row by row:', same)
