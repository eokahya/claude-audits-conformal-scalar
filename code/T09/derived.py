"""derived.py -- assemble(inputs): recompute every T09 target from the printed inputs.

Task T09 (audit of Papers A = arXiv:1409.7753v2 and B = arXiv:1704.05880v3): localization identities for the
non-integrable powers (4/y)^D, (4/y)^(D-1), (4/y)^(D-2):
  A (105)/B (138)  Box f(y) = H^2 L[f] + Res[y^(D/2-2) f] Cres (i/sqrt(-g)) delta^D
  A (106)-(108)/B (139)-(141)  extraction of Box from (4/y)^q
  A (109)/B (142)  the zero carrying the delta function
  A (110)-(112)/B (143)-(145)  "add zero", D -> 4, rescaling to (1/y)^(D-2)
  A (113)/B (146), A (114)/B (147)  composition for (1/y)^(D-1), (1/y)^D
  A (115),(116)/B (148),(149), B (150)  moving a^n through Box, Box^2, Box d_0 acting on delta^D

Method (all SymPy, exact):
  * L is DERIVED from the coefficients of Box (A (62)) by the chain rule on y = a a' H^2 (r^2 - dEta^2),
    with the Laplacian in D-1 spatial dimensions acting on a function of r = |x - x'|.
  * the delta coefficient of Box (4/y)^(D/2-1) follows from the propagator equation
    (Box - xi R) i Delta_cf = i delta/sqrt(-g) with i Delta_cf = NF (4/y)^pF  (A (34)).
  * extraction: L[(4/y)^q] = alpha_q (4/y)^(q+1) + beta_q (4/y)^q  =>  (4/y)^(q+1) = (B - beta_q)/alpha_q (4/y)^q.
  * nonlocal parts are polynomials in the formal symbol B = Box/H^2 acting on Lg = (4/y)ln(y/4) and Z = 4/y;
    local parts are K * P(B) delta^D/a^D with K = i H^-D pi^(D/2)/((D-4)(D-3)Gamma(D/2)4^(D/2)), exact in D.
  * commutation rules: Box (or Box^2, Box d_0) applied to a^n f(eta, x) for a generic f, n and D symbolic,
    and the coefficients of the ansatz basis solved for.

assemble(inputs) returns a dict of all derived objects (keys documented in the function).
Runtime: about 2 s.
"""
import sympy as sp
from printed_inputs import D, H, B, Lg, Z, INPUTS

Y = sp.Symbol('y', positive=True)
zz = sp.Symbol('z', positive=True)      # z = 4/y
eps = sp.Symbol('epsilon')              # D = 4 + epsilon
n = sp.Symbol('n')


def scale_factor(dota_pow, eta):
    """a(eta) solving d a/d eta = H a^p (p = dota_pow) with a -> 0 as eta -> -infinity; p = 2 gives -1/(H eta)."""
    p = dota_pow
    if p == 2:
        return -1/(H*eta)
    return (-(p - 1)*H*eta)**(-1/(p - 1))


def derive_L(inputs):
    """Pointwise action of Box on f(y) from A (62): returns (A2(y), A1(y)) with Box f = A2 f'' + A1 f'."""
    c = inputs['box']
    eta = sp.Symbol('eta', negative=True); etp = sp.Symbol('etap', negative=True); r = sp.Symbol('r', positive=True)
    a = scale_factor(inputs['dota_pow'], eta); ap = scale_factor(inputs['dota_pow'], etp)
    y = a*ap*H**2*(r**2 - (eta - etp)**2)
    ye, yee, yr, yrr = sp.diff(y, eta), sp.diff(y, eta, 2), sp.diff(y, r), sp.diff(y, r, 2)
    A2 = (c['c_tt']*ye**2 + c['c_lap']*yr**2)/a**2
    A1 = (c['c_tt']*yee + c['c_lap']*(yrr + (D - 2)*yr/r))/a**2 + c['c_t']*H*ye/a
    r2 = Y/(a*ap*H**2) + (eta - etp)**2
    out = []
    for X in (A2, A1):
        X = sp.expand(sp.simplify(X))
        X = sp.expand(X.subs(r, sp.sqrt(r2)))
        X = sp.simplify(X)
        out.append(sp.expand(X))
    return tuple(out)


def make_Lop(L2, L1):
    """Return the pointwise operator f(y) -> (L2 f'' + L1 f')/H^2  (i.e. Box/H^2 away from coincidence)."""
    return lambda f: sp.expand((L2*sp.diff(f, Y, 2) + L1*sp.diff(f, Y))/H**2)


def alpha_beta(Lop, q):
    """L[z^q]/z^q = alpha*(4/y) + beta ; return (alpha, beta)."""
    ratio = sp.simplify(sp.powsimp(sp.expand(Lop((4/Y)**q)/(4/Y)**q), force=True))
    ratio = sp.expand(ratio)
    beta = sp.simplify(ratio.subs(Y, sp.oo)) if ratio.has(Y) else ratio
    beta = sp.limit(ratio, Y, sp.oo)
    alpha = sp.simplify((ratio - beta)*Y/4)
    assert sp.simplify(sp.diff(alpha, Y)) == 0, ('L[z^q] not of the form alpha z^(q+1) + beta z^q', ratio)
    return sp.simplify(alpha), sp.simplify(beta)


def to_basis(expr):
    """Rewrite a D=4 nonlocal expression in z, z ln z as a combination of Lg = (4/y)ln(y/4) = -z ln z and Z = z."""
    expr = sp.expand(sp.expand_log(expr, force=True))
    cL = expr.coeff(sp.log(zz)).coeff(zz)          # coefficient of z ln z
    rest = sp.expand(expr - cL*zz*sp.log(zz))
    cZ = rest.coeff(zz)
    assert sp.simplify(rest - cZ*zz) == 0, rest
    return sp.simplify(-cL)*Lg + sp.simplify(cZ)*Z


def commutation_rules(inputs):
    """Derive (115), (116), (150): coefficients of the ansatz bases.  f = f(eta, x) generic, one spatial coordinate
    (D enters only through the friction coefficient c_t of Box; Lap commutes with a(eta))."""
    c = inputs['box']
    eta = sp.Symbol('eta', negative=True); x = sp.Symbol('x')
    a = scale_factor(inputs['dota_pow'], eta)
    f = sp.Function('f')(eta, x)
    box = lambda g: c['c_tt']*a**-2*sp.diff(g, eta, 2) + c['c_t']*H*a**-1*sp.diff(g, eta) + c['c_lap']*a**-2*sp.diff(g, x, 2)
    d0 = lambda g: sp.diff(g, eta)
    lap = lambda g: sp.diff(g, x, 2)

    def solve(lhs, basis):
        cs = sp.symbols(f'k0:{len(basis)}')
        expr = sp.expand(sp.powsimp(sp.expand((lhs - sum(ci*bi for ci, bi in zip(cs, basis)))/a**n), force=True))
        # collect over derivatives of f (independent jet variables) and powers of eta
        derivs = sorted(expr.atoms(sp.Derivative), key=sp.default_sort_key) + [f]
        jets = sp.symbols(f'j0:{len(derivs)}')
        e2 = expr.subs(dict(zip(derivs, jets)), simultaneous=True)
        e2 = sp.expand(sp.powsimp(e2, force=True))
        eqs = sp.Poly(e2, *jets).coeffs()
        eqs2 = []
        for q in eqs:
            q = sp.expand(sp.powsimp(sp.expand(q), force=True))
            eqs2 += sp.Poly(q, eta, 1/eta).coeffs() if q.has(eta) else [q]
        sol = sp.solve(eqs2, cs, dict=True)
        assert len(sol) == 1, sol
        return [sp.factor(sol[0][ci]) for ci in cs]

    an = a**n
    # (115): Box a^n f = k0 a^n Box f + k1 H^2 a^n f + k2 H a^(n-1) d0 f
    b115 = [an*box(f), H**2*an*f, H*a**(n - 1)*d0(f)]
    k115 = solve(box(an*f), b115)
    # (116)
    b116 = [an*box(box(f)), H**2*an*box(f), H*a**(n - 1)*d0(box(f)), H**3*a**(n - 1)*d0(f),
            H**2*a**(n - 2)*lap(f), H**4*an*f]
    k116 = solve(box(box(an*f)), b116)
    # (150): Box a^n d0 f = k0 a^n Box d0 f + k1 H^2 a^n d0 f + k2 H a^(n-1) d0^2 f
    b150 = [an*box(d0(f)), H**2*an*d0(f), H*a**(n - 1)*d0(d0(f))]
    k150 = solve(box(an*d0(f)), b150)
    return k115, k116, k150


def assemble(inputs=INPUTS, with_commutators=True):
    """Recompute all T09 targets from `inputs` (see printed_inputs.INPUTS). Returns dict with keys
    'L2','L1'            pointwise Box f = L2 f'' + L1 f'  (target form H^2(4y-y^2), H^2 D(2-y))
    'prop_check'         L[z^pF] - xiR/H^2 z^pF (must be 0 for the propagator to solve its equation away from y=0)
    'Cres'               delta coefficient in (105)
    '106' {'c'}, '107' {'c1','c2'}, '108' {'c1','c2'}, '109' {'beta','cdelta'}
    '110' {'c1','cdelta','c2','mix'}, '111' {'loc','nonloc'}, '112','113','114' {'locP','nonlocQ'}
    '115','116','150' coefficient lists in the printed bases.
    """
    out = {}
    L2, L1 = derive_L(inputs)
    out['L2'], out['L1'] = L2, L1
    Lop = make_Lop(L2, L1)
    pF, NF = inputs['pF'], inputs['NF']
    # propagator: pointwise equation and delta coefficient
    out['prop_check'] = sp.simplify(sp.powsimp(Lop((4/Y)**pF) - inputs['xiR']/H**2*(4/Y)**pF, force=True))
    # Box z^pF  contains  (src_rhs/NF) delta/a^D ;  f = c y^-pF = c 4^-pF z^pF
    cdel_zp = inputs['src_rhs']/NF                        # coefficient of delta/a^D in Box z^pF (includes the i)
    out['Cres'] = sp.simplify(sp.gammasimp(4**(-pF)*cdel_zp/sp.I))   # (105): Res * Cres * i/sqrt(-g)
    # extraction (106)-(108)
    for key, q in (('106', D - 1), ('107', D - 2), ('108', D - 3)):
        al, be = alpha_beta(Lop, q)
        # z^(q+1) = (1/al) B z^q - (be/al) z^q
        out[key] = {'c1': sp.simplify(1/al), 'c2': sp.simplify(-be/al)}
    out['106'] = {'c': out['106']['c1'], 'remainder': out['106']['c2']}
    # (109): Box/H^2 z^pF = beta z^pF + (cdel/H^2) i delta/a^D
    alh, beh = alpha_beta(Lop, D/2 - 1)
    out['109'] = {'alpha': alh, 'beta': beh, 'cdelta': sp.simplify(sp.gammasimp(cdel_zp/sp.I/H**2))}
    # (110) = (108) - c1 * (109)
    c1, c2 = out['108']['c1'], out['108']['c2']
    out['110'] = {'c1': c1, 'cdelta': out['109']['cdelta'], 'c2': c2, 'mix': sp.simplify(-c1*beh/c2)}
    # (111): local exact; nonlocal D -> 4
    loc111 = sp.simplify(sp.gammasimp(c1*out['109']['cdelta']))
    zD3, zh = zz**(D - 3), zz**(D/2 - 1)
    nl_B = sp.series((c1*(zD3 - zh)).subs(D, 4 + eps), eps, 0, 1).removeO()
    nl_0 = sp.series((c2*zD3 + c1*beh*zh).subs(D, 4 + eps), eps, 0, 1).removeO()
    out['111'] = {'loc': loc111, 'nonloc': sp.expand(B*to_basis(nl_B) + to_basis(nl_0))}
    # (112): (1/y)^(D-2) = 4^(2-D) (4/y)^(D-2); K-normalized local polynomial, nonlocal 4^-D * Q
    K = sp.I*H**(-D)*sp.pi**(D/2)/((D - 4)*(D - 3)*sp.gamma(D/2)*4**(D/2))
    locP112 = sp.simplify(sp.gammasimp(4**(2 - D)*sp.I*loc111/K))
    out['112'] = {'locP': sp.factor(locP112), 'nonlocQ': sp.expand(16*out['111']['nonloc'])}
    # (113): (1/y)^(D-1) = 4^(1-D) z^(D-1) = 1/4 (c1 B + c2) (1/y)^(D-2)   [c's from (107)]
    e1, e2 = out['107']['c1'], out['107']['c2']
    op113 = (e1*B + e2)/4
    locP113 = sp.expand(sp.simplify(sp.expand(op113*locP112)))
    nonloc113 = sp.expand((op113.subs(D, 4))*out['112']['nonlocQ'])
    out['113'] = {'locP': sp.collect(sp.expand(sp.factor_terms(locP113)), B, sp.factor), 'nonlocQ': nonloc113}
    # (114): (1/y)^D = 4^-D z^D = 1/4 c B (1/y)^(D-1)   [c from (106)]
    op114 = out['106']['c']*B/4
    locP114 = sp.expand(op114*locP113)
    nonloc114 = sp.expand(op114.subs(D, 4)*nonloc113)
    out['114'] = {'locP': sp.collect(locP114, B, sp.factor), 'nonlocQ': nonloc114}
    # composition check against prior-verified KW07 (I.153) (4/y units): 4^(D-1)(1/y)^(D-1) nonlocal = 4^(D-1) 4^-D Q113
    out['113_in_4y_units'] = sp.expand(nonloc113/4)
    if with_commutators:
        k115, k116, k150 = commutation_rules(inputs)
        out['115'], out['116'], out['150'] = k115, k116, k150
    return out


def corrected_outputs():
    """Sequential pass: the T09 results later tasks must use (T11, T12, T23, T24, T26).
    The ledger does not change any T09 input, so this is assemble(CORRECTED_INPUTS).  Use
      '112','113' {'locP','nonlocQ'}  (= printed A (112), (113) = B (145), (146))
      '114' {'locP','nonlocQ'}         (= derived A (114') = B (147'), NOT the printed nonlocal part)
      '115','116','150'                (= printed)
    Normalization: (1/y)^n = K*locP(B) delta^D/a^D + 4^-D*nonlocQ(B; Lg, Z) + O(D-4), B = Box/H^2."""
    from printed_inputs import CORRECTED_INPUTS
    return assemble(CORRECTED_INPUTS)


if __name__ == '__main__':
    import time
    t0 = time.time()
    res = corrected_outputs()   # = assemble(INPUTS): no ledger entry changes a T09 input
    for k, v in res.items():
        print(f'{k:16s}: {v}')
    print(f'runtime {time.time() - t0:.1f} s')
