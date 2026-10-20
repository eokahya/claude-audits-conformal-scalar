"""derived.py -- core derivation library for task T29 (Paper C: SK mode equation, late-time particular
solutions (28)-(33), local correction (44); physical-frame equations A (130)-(133), B (2), (177)-(178)).

Purpose
    Recompute every T29 target from the printed INPUTS (printed_inputs.py) with SymPy.  The function
    assemble(inputs) returns a dictionary of derived targets, so that a later correction of an input (for
    example of the local coefficients of C (43)) can be propagated by calling assemble() again.

Targets computed (keys of the returned dictionary)
    'tree_mode'          C (23): u~0(eta,k) from the zeroth-order equation, Bunch-Davies, Wronskian = i.
    'R0_flat'            footnote 1: R~ of the flat rescaled background = 0.
    'conformal_eq'       C (26): (-d_eta^2 - k^2) u~1 = sign * int deta' u~0 int d^3x' M^2_1 e^{ik.(x'-x)}.
    't_operator'         C (27): coefficients (c2, c1, c0) of  c2 d_t^2 + c1 H d_t + c0  acting on u~1, and the
                         prefactor of the source.  Derived by acting on exp(lambda t).
    'frame_D'            general-D relation between the rescaled-frame operator and the original-frame operator
                         for u = a^{-(D-2)/2} u~ (the latter contains (D-1) H d_t and xi R = D(D-2)H^2/4).
    'particular'         C (28)-(33): late-time particular solutions for the sources a, 1, 1/a, a ln a, ln a,
                         ln(a)/a, for the derived operator (c = derived) and for the printed operator (c = 3).
    'local_Q'            the local source per u~0 of the physical-time equation (all delta^4 terms of C (43)).
    'local_Q_late'       its late-time expansion (powers of 1/a, L = ln a).
    'local_u1'           the non-falling late-time part of u~1 (coefficients of ln^2 a and ln a), C (44).
    'u_local'            u~0 + kappa^2 u~1 at late times, in the form (1/sqrt(2k)) {1 + kappa^2 H^2 [...]}.
    'sk'                 SK y-substitutions (15)-(18) built from the Wightman function and the relations used
                         for reality and causality; the +- rule (sign, local terms).

Method
    Plane waves F(eta) exp(i k.x) are represented by F(eta).  The physical-time operator is read off by acting
    on exp(lambda t) = a^{lambda/H}.  Particular solutions of (theta^2 + c theta) [a^n Q(L)] = a^n P(L)
    (theta = a d/da = H^{-1} d/dt) are found by undetermined coefficients, with resonances handled.  The local
    source uses the literal distributional reading of C (43) (inputs['log_reading'] = 'L'); 'S' and 'R' are
    alternative readings.

Sequential pass (added)
    'structure' also knows the two non-counterterm structures of the R2 bookkeeping, 'lapbox' = a^-2 Lap Box (S7)
    and 'Hlapd0' = (H/a^3) Lap d0 (S9).  late_effect_table() gives the late-time effect of a unit coefficient of
    every local structure (with and without ln(aa')); step_reference() recomputes the printed-input step (reference
    for NEW errors of Paper C); corrected_outputs() recomputes every target from corrected_inputs.VARIANTS.

Expected result
    Running this file prints the assembled targets and the sequential-pass block (see expected_output/derived.txt).
    Runtime: ~15 s.
"""
import sympy as sp
from printed_inputs import INPUTS, H, k, eps, Dc1, Dc2, Dc3, Dc4, kappa, D, EPS_VALUE

eta = sp.Symbol('eta', negative=True)
etap = sp.Symbol('etap', negative=True)
t = sp.Symbol('t', real=True)
lam = sp.Symbol('lambda')
A = sp.Symbol('a', positive=True)      # scale factor as a variable (late-time expansions)
L = sp.Symbol('L', real=True)          # L = ln a
w = sp.Symbol('w', positive=True)      # w = 1/a


def a_of(e):
    """C (2): a(eta) = -1/(H eta)."""
    return -1/(H*e)


# ---------------------------------------------------------------------------------------------
# operators on plane waves  F(eta) exp(i k.x)
# ---------------------------------------------------------------------------------------------
def box_pw(F, inputs):
    """C (12): de Sitter Box acting on F(eta) e^{i k.x}:  a^-2 [c_tt F'' + c_t a H F' + c_lap (-k^2) F]."""
    ctt, ct, clap = inputs['box']
    a = a_of(eta)
    return (ctt*sp.diff(F, eta, 2) + ct*a*H*sp.diff(F, eta) + clap*(-k**2)*F)/a**2


def structure(name, F, inputs):
    """The six local structures of C (43), acting (with respect to x) on F(eta) e^{i k.x}."""
    a = a_of(eta)
    if name == 'box2':
        return box_pw(box_pw(F, inputs), inputs)
    if name == 'H2box':
        return H**2*box_pw(F, inputs)
    if name == 'H4':
        return H**4*F
    if name == 'lap':
        return H**2/a**2*(-k**2)*F
    if name == 'd0box':
        return H/a*sp.diff(box_pw(F, inputs), eta)
    if name == 'd0':
        return H**3/a*sp.diff(F, eta)
    if name == 'lapbox':                       # a^-2 Lap Box   (T10 S7 = Lap Box = a^2 x this)
        return (-k**2)*box_pw(F, inputs)/a**2
    if name == 'Hlapd0':                       # (H/a^3) Lap d0 (T10 S9 = H a^-1 Lap d0 = a^2 x this)
        return H/a**3*(-k**2)*sp.diff(F, eta)
    raise ValueError(name)


STRUCTS = ['box2', 'H2box', 'H4', 'lap', 'd0box', 'd0', 'lapbox', 'Hlapd0']
STRUCT_LABEL = {'box2': 'Box^2 [S1]', 'H2box': 'H^2 Box [S2]', 'H4': 'H^4 [S3]', 'lap': '(H^2/a^2) Lap [S4]',
                'd0box': '(H/a) d0 Box [S5]', 'd0': '(H^3/a) d0 [S6]', 'lapbox': 'a^-2 Lap Box [S7]',
                'Hlapd0': '(H/a^3) Lap d0 [S9]'}


def normal_order(name, inputs, nmax=4):
    """Write the structure as  sum_n c_n(eta) d_eta^n  (all coefficient functions to the left).
    Returns {n: c_n(eta)}; verified by re-assembly on a generic function."""
    f = sp.Function('f')
    expr = sp.expand(structure(name, f(eta), inputs))
    coeffs = {}
    for n in range(nmax + 1):
        d = sp.Derivative(f(eta), (eta, n)) if n > 0 else f(eta)
        coeffs[n] = sp.simplify(expr.coeff(d))
    rec = sum(coeffs[n]*(sp.Derivative(f(eta), (eta, n)) if n > 0 else f(eta)) for n in coeffs)
    assert sp.simplify(sp.expand(rec - expr)) == 0
    return coeffs


def apply_literal(name, coef, F, inputs):
    """Literal distributional meaning of  int d^4x' coef(eta, eta') O_x delta^4(x-x') F(x'), O_x acting on delta
    with respect to x (coefficient functions of O_x and coef to the left):
        = sum_n c_n(eta) d^n/deta'^n [coef(eta, eta') F(eta')] at eta' = eta   (since d_eta delta = -d_eta' delta).
    coef is a SymPy expression in eta and etap; F an expression in eta."""
    cn = normal_order(name, inputs)
    G = coef*F.subs(eta, etap)
    tot = 0
    for n, c in cn.items():
        if c != 0:
            tot += c*sp.diff(G, etap, n)
    return tot.subs(etap, eta)


def local_operator_on(F, inputs, reading=None):
    """Sum over all delta^4 terms of C (43) of  int d^4x' [coefficient x operator_x delta^4(x-x')] F(x'),
    i.e. the bracket (...) of  -iM^2_local = local_prefactor * i kappa^2 a^2 (...) delta^4,  applied to F.

    reading 'L' (literal): int d^4x' ln(a a') O_x delta^4(x-x') F(x') = ln a O F + O[ln a F]
    reading 'S'          : 2 ln a O F
    reading 'R'          : O[2 ln a F]
    inputs['extra_local'] (optional): list of (structure name, coef(eta, etap)) for further delta^4 terms
    (e.g. finite local terms not of counterterm form, from the global tests G05/G09); always read literally.
    """
    reading = reading or inputs['log_reading']
    lna = sp.log(a_of(eta))
    tot = 0
    for s, c in inputs['local_A'].items():
        tot += c*structure(s, F, inputs)
    for s, c in inputs['local_B'].items():
        if reading == 'L':
            tot += c*(lna*structure(s, F, inputs) + structure(s, lna*F, inputs))
        elif reading == 'S':
            tot += c*2*lna*structure(s, F, inputs)
        elif reading == 'R':
            tot += c*structure(s, 2*lna*F, inputs)
        else:
            raise ValueError(reading)
    for s, coef in inputs.get('extra_local', []):
        tot += apply_literal(s, coef, F, inputs)
    return tot


# ---------------------------------------------------------------------------------------------
# tree mode, conformal and physical-time mode equations
# ---------------------------------------------------------------------------------------------
def tree_mode(inputs):
    """C (23): solve (-d_eta^2 - k^2) u = 0 (C (20) at order kappa^0 with R~_0 = 0, footnote 1);
    Bunch-Davies positive frequency; canonical Wronskian u u*' - u' u* = i (pi~ = phi~' in the flat frame)."""
    f = sp.Function('f')
    sol = sp.dsolve(-sp.diff(f(eta), eta, 2) - k**2*f(eta), f(eta)).rhs
    # pick the positive-frequency branch exp(sgn*i*k*eta), sgn = inputs['u0_exponent_sign']
    sgn = inputs['u0_exponent_sign']
    Cn = sp.Symbol('C_n', positive=True)
    u = Cn*sp.exp(sgn*sp.I*k*eta)
    assert sp.simplify(-sp.diff(u, eta, 2) - k**2*u) == 0
    # check that it is contained in the general solution (dsolve basis exp(+-i k eta))
    assert sol.has(sp.exp(sp.I*k*eta)) or sol.has(sp.sin(k*eta))
    W = sp.simplify(u*sp.conjugate(sp.diff(u, eta)) - sp.diff(u, eta)*sp.conjugate(u))
    Cval = sp.solve(sp.Eq(W, sp.I), Cn)
    u = sp.simplify(u.subs(Cn, Cval[0]))
    W = sp.simplify(u*sp.conjugate(sp.diff(u, eta)) - sp.diff(u, eta)*sp.conjugate(u))
    return u, W


def t_operator(inputs):
    """C (27): convert the conformal operator of C (26), (-d_eta^2 - k^2), to physical time
    t = -ln(-H eta)/H (a = e^{Ht}, d_eta = a d_t).  Acting on exp(lambda t) = a^{lambda/H}:
        (-d_eta^2 - k^2) e^{lambda t} = -a^2 [c2 lambda^2 + c1 H lambda + c0] e^{lambda t}.
    Returns (c2, c1, c0, prefactor) with prefactor = the factor multiplying the conformal source when the
    equation is written as [c2 d_t^2 + c1 H d_t + c0] u~1 = prefactor * (r.h.s. of (26))."""
    a = a_of(eta)
    f = a**(lam/H)
    expr = sp.simplify((-sp.diff(f, eta, 2) - k**2*f)/f)       # = -a^2 [ ... ]
    br = sp.expand(sp.simplify(expr/(-a**2)))
    poly = sp.Poly(br, lam)
    c2 = sp.simplify(poly.coeff_monomial(lam**2))
    c1 = sp.simplify(poly.coeff_monomial(lam)/H)
    c0 = sp.simplify(poly.coeff_monomial(1))
    prefactor = sp.simplify(1/(-a**2))
    return c2, c1, c0, prefactor


def frame_D():
    """General D.  Rescaled frame: flat operator -(d_eta^2 + k^2) -> -a^2 [d_t^2 + H d_t + k^2/a^2].
    Original frame: d_mu(a^{D-2} eta^{mu nu} d_nu) - xi R a^D on F(eta) e^{ik.x}, divided by -a^D.
    Acting on exp(lambda t); returns both brackets and checks
        [d_t^2 + H d_t + k^2/a^2] (a^p u) = a^p [d_t^2 + (2p+1) H d_t + p(p+1) H^2 + k^2/a^2] u,  p = (D-2)/2,
    and that xi R = p(p+1) H^2 for the conformal xi."""
    a = a_of(eta)
    f = a**(lam/H)
    xi = INPUTS['xi_D']
    R = INPUTS['R_dS']
    resc = sp.expand(sp.simplify((-sp.diff(f, eta, 2) - k**2*f)/f/(-a**2)))
    orig_op = (sp.diff(a**(D - 2)*(-1)*sp.diff(f, eta), eta) + a**(D - 2)*(-k**2)*f - xi*R*a**D*f)
    orig = sp.expand(sp.simplify(orig_op/f/(-a**D)))
    p = (D - 2)/2
    # operator identity with a test function u(t) = exp(mu t): a^p u = exp((mu + pH) t)
    mu = sp.Symbol('mu')
    lhs = ((mu + p*H)**2 + H*(mu + p*H))                     # [d_t^2 + H d_t] on exp((mu+pH)t), /exp
    rhs = (mu**2 + (2*p + 1)*H*mu + p*(p + 1)*H**2)
    ok_identity = sp.simplify(lhs - rhs) == 0
    ok_xiR = sp.simplify(xi*R - p*(p + 1)*H**2) == 0
    return {'rescaled_bracket': sp.collect(resc, lam), 'original_bracket': sp.collect(sp.simplify(orig), lam),
            'identity_ok': ok_identity, 'xiR_equals_p(p+1)H^2': ok_xiR,
            'friction_original': sp.simplify(2*p + 1), 'mass_original': sp.simplify(p*(p + 1)*H**2)}


def conformal_identity_D():
    """Check  d_mu(a^{D-2} d^mu phi) - xi R a^D phi = a^{(D+2)/2} d^2 phi~  for phi = a^{-(D-2)/2} phi~
    on a plane wave (symbolic, general D)."""
    F = sp.Function('F')
    p = (D - 2)/2
    a = a_of(eta)
    phi = a**(-p)*F(eta)
    xi = INPUTS['xi_D']
    R = INPUTS['R_dS']
    lhs = sp.diff(a**(D - 2)*(-1)*sp.diff(phi, eta), eta) + a**(D - 2)*(-k**2)*phi - xi*R*a**D*phi
    rhs_flat = -sp.diff(F(eta), eta, 2) - k**2*F(eta)
    ratio = sp.simplify(sp.expand(lhs)/rhs_flat)
    return sp.simplify(ratio)


# ---------------------------------------------------------------------------------------------
# late-time particular solutions
# ---------------------------------------------------------------------------------------------
def particular(c, n, P):
    """Particular solution Q(L) of (theta^2 + c theta)[a^n Q] = a^n P(L), theta = a d/da, L = ln a:
         (n^2 + c n) Q + (2n + c) Q' + Q'' = P   (prime = d/dL).
    Homogeneous pieces (a^0, a^{-c}) are not added.  Returns Q (a polynomial in L)."""
    P = sp.expand(P)
    m = sp.degree(P, L) if P.has(L) else 0
    A0 = sp.expand(n**2 + c*n)
    A1 = sp.expand(2*n + c)
    if A0 != 0:
        lo, hi = 0, m
    elif A1 != 0:
        lo, hi = 1, m + 1
    else:
        lo, hi = 2, m + 2
    q = sp.symbols('q0:%d' % (hi + 1))
    Q = sum(q[j]*L**j for j in range(lo, hi + 1))
    eq = sp.expand(A0*Q + A1*sp.diff(Q, L) + sp.diff(Q, L, 2) - P)
    sol = sp.solve(sp.Poly(eq, L).all_coeffs(), q[lo:hi + 1], dict=True)[0]
    return sp.expand(Q.subs(sol))


SOURCES_28_33 = [  # (label, printed eq, n, P(L)) for r.h.s. = a^n P(ln a)
    ('a', '(28)', 1, sp.Integer(1)),
    ('1', '(29)', 0, sp.Integer(1)),
    ('1/a', '(30)', -1, sp.Integer(1)),
    ('a ln a', '(31)', 1, L),
    ('ln a', '(32)', 0, L),
    ('ln(a)/a', '(33)', -1, L),
]


def particular_table(c):
    """u~1 (late time, up to homogeneous terms) for the six sources of C (28)-(33), for the operator
    d_t^2 + c H d_t (+ k^2/a^2, subleading): u~1 = a^n Q(L) / H^2."""
    out = {}
    for lab, eq, n, P in SOURCES_28_33:
        Q = particular(c, n, P)
        out[lab] = sp.expand(A**n*Q/H**2)
    return out


# ---------------------------------------------------------------------------------------------
# late-time expansion helpers
# ---------------------------------------------------------------------------------------------
def to_late(expr):
    """Substitute eta = -1/(H a) and write ln a = L; returns an expression in A (= a) and L."""
    e = expr.subs(eta, -1/(H*A))
    e = sp.expand(sp.expand_log(e, force=True))
    e = e.subs(sp.log(A), L)
    e = sp.expand(sp.expand_log(e, force=True)).subs(sp.log(A), L)
    return sp.expand(e)


def split_powers(e):
    """Return {n: coefficient (polynomial in L)} for e = sum_n a^n c_n(L) (finite sum)."""
    e = sp.expand(e.subs(A, 1/w))
    out = {}
    for term in sp.Add.make_args(e):
        pw = sp.degree(term, w) if term.has(w) else 0
        if term.has(w):
            # allow negative powers of w (positive powers of a)
            pw = sp.Poly(term*w**10, w).monoms()[0][0] - 10
        coef = sp.simplify(term/w**pw)
        out[-pw] = sp.expand(out.get(-pw, 0) + coef)
    return out


# ---------------------------------------------------------------------------------------------
# local source and the late-time local correction
# ---------------------------------------------------------------------------------------------
def local_source_Q(inputs, reading=None):
    """Source per u~0 of the physical-time equation  [c2 d_t^2 + c1 H d_t + c0] u~1 = Q(eta) u~0(eta),
    from all delta^4 terms of C (43):
       M^2 = i (-iM^2)  (definition of -iM^2 as the 1PI function, consistent with C (9));
       M^2_1,local = local_prefactor * i * i * a^2 (...) delta^4 = -local_prefactor a^2 (...) delta^4;
       C (26): (-d_eta^2 - k^2) u~1 = -eq9_sign * int M^2_1 Phi~0 e^{-ik.x};
       C (27): multiply by prefactor = -1/a^2 (from t_operator)."""
    u0, _ = tree_mode(inputs)
    a = a_of(eta)
    c2, c1, c0, pref = t_operator(inputs)
    O_u0 = local_operator_on(u0, inputs, reading)                # (...) applied to u~0 (times e^{ik.x})
    M2_on_u0 = -inputs['local_prefactor']*a**2*O_u0              # int d^4x' M^2_1,local Phi~0 e^{-ik.x}
    conf_rhs = -inputs['eq9_sign']*M2_on_u0                      # r.h.s. of (26)
    t_rhs = pref*conf_rhs                                        # r.h.s. of (27)
    Q = sp.simplify(sp.expand(t_rhs/u0))
    return sp.expand(Q)


def late_u1_local(inputs, reading=None, c=None):
    """Non-falling late-time part of u~1 for the local source.  Returns (Q_late_dict, u1_nonfalling) where
    u1_nonfalling multiplies 1/sqrt(2k) (i.e. u~1 -> (1/sqrt(2k)) * u1_nonfalling + const + falling)."""
    Q = local_source_Q(inputs, reading)
    Ql = split_powers(to_late(Q))
    if c is None:
        c2, c1, c0, pref = t_operator(inputs)
        c = c1 if inputs.get('c_override') is None else inputs['c_override']
    # source R = Q u~0;  u~0 = exp(i k/(H a))/sqrt(2k) = (1/sqrt(2k)) sum_j (i k/(H a))^j / j!
    nmax = max([n for n in Ql if Ql[n] != 0] + [0])
    R = {}
    for n, cn in Ql.items():
        for j in range(0, nmax + 1):
            m = n - j
            R[m] = sp.expand(R.get(m, 0) + cn*(sp.I*k/H)**j/sp.factorial(j))
    u1 = 0
    for n, Pn in R.items():
        if n >= 0 and Pn != 0:
            u1 += A**n*particular(c, n, sp.expand(Pn))/H**2
    return Ql, sp.expand(u1)


# ---------------------------------------------------------------------------------------------
# SK substitutions (15)-(18) from the Wightman function
# ---------------------------------------------------------------------------------------------
def sk_y():
    """Build y_{pm pm} from the Wightman function of the rescaled field.
    W(x;x') = <phi~(x) phi~(x')> = (aa')^{D/2-1} F(y_W),  y_W = aa'H^2 [r^2 - (eta - eta' - i delta)^2]
    (mode sum with exp(-ik(eta-eta')) converges for Im(eta-eta') < 0).
    ++ : T-ordered  = theta(eta-eta') W(x;x') + theta(eta'-eta) W(x';x)  -> (|eta-eta'| - i delta)^2
    +- : <phi~(x') phi~(x)> = W(x';x)                                   -> (eta - eta' + i delta)^2
    -+ : <phi~(x) phi~(x')> = W(x;x')                                   -> (eta - eta' - i delta)^2
    -- : anti-T-ordered                                                 -> (|eta-eta'| + i delta)^2
    """
    r, dl = sp.symbols('r delta', positive=True)
    a, ap = sp.symbols('a ap', positive=True)
    de = sp.Symbol('Delta_eta', real=True)          # eta - eta'
    yW = lambda d: a*ap*H**2*(r**2 - (d - sp.I*dl)**2)
    y = {'++': a*ap*H**2*(r**2 - (sp.Abs(de) - sp.I*dl)**2),
         '+-': yW(-de).subs(de, de),                # W(x';x): eta' - eta - i delta = -(eta - eta' + i delta)
         '-+': yW(de),
         '--': a*ap*H**2*(r**2 - (sp.Abs(de) + sp.I*dl)**2)}
    y['+-'] = sp.expand(y['+-'])
    return y, (r, dl, a, ap, de)


def sk_relations():
    """Relations behind causality and reality of M^2_ret (C text below (20)):
       eta' > eta : y_{+-} = y_{++};   eta > eta' : y_{+-} = conj(y_{++})."""
    y, (r, dl, a, ap, de) = sk_y()
    pos = sp.Symbol('s', positive=True)
    later = sp.simplify((y['+-'] - y['++']).subs(de, -pos))           # eta - eta' = -s < 0
    earlier = sp.simplify((y['+-'] - sp.conjugate(y['++'])).subs(de, pos))
    mm_conj = sp.simplify((y['--'] - sp.conjugate(y['++'])).subs(de, pos))
    mp_conj = sp.simplify((y['-+'] - sp.conjugate(y['+-'])).subs(de, pos))
    return {'y': y, 'y+- - y++ (eta<eta\')': later, 'y+- - conj(y++) (eta>eta\')': earlier,
            'y-- - conj(y++)': mm_conj, 'y-+ - conj(y+-)': mp_conj}


# ---------------------------------------------------------------------------------------------
# the assembly
# ---------------------------------------------------------------------------------------------
def assemble(inputs=None):
    """Recompute all T29 targets from an inputs dictionary (default: printed_inputs.INPUTS)."""
    inputs = dict(INPUTS if inputs is None else inputs)
    out = {}
    u0, W = tree_mode(inputs)
    out['tree_mode'] = u0
    out['tree_wronskian'] = W
    out['R0_flat'] = 0 if inputs['background_flat'] else None
    c2, c1, c0, pref = t_operator(inputs)
    out['t_operator'] = (c2, c1, c0)
    out['t_source_prefactor'] = pref
    c_used = c1 if inputs.get('c_override') is None else inputs['c_override']
    out['c_used'] = c_used
    out['frame_D'] = frame_D()
    out['particular'] = {('c=%s' % c1): particular_table(c1), 'c=3': particular_table(3)}
    Q = local_source_Q(inputs)
    out['local_Q'] = Q
    Ql, u1 = late_u1_local(inputs, c=c_used)
    out['local_Q_late'] = Ql
    out['local_u1'] = sp.collect(u1, L)
    # u~_local ~ (1/sqrt(2k)) {1 + kappa^2 * u1}
    out['u_local'] = sp.collect(sp.expand(u1), L)
    # u~_local at late times, in the paper's form  (1/sqrt(2k)) {1 - kappa^2 H^2/(2^4 pi^2) [ ... ]}:
    #   bracket_eps = -u1/(H^2 eps), with Delta c3 expressed through Delta c3 = eps * Delta c3hat
    Dc3hat = sp.Symbol('Delta_c3hat', real=True)
    out['u_local_paper_form'] = sp.collect(sp.expand(-u1.subs(Dc3, eps*Dc3hat)/(H**2*eps)), L)
    out['Delta_c3hat'] = Dc3hat
    # growing sources r.h.s. = A a ln a + B a  (the form used for C (56)):
    Asym, Bsym = sp.symbols('A_src B_src')
    out['growing_combination'] = {
        'c=%s' % c1: sp.collect(sp.expand(Asym*A*particular(c1, 1, L)/H**2 + Bsym*A*particular(c1, 1, 1)/H**2), A),
        'c=3': sp.collect(sp.expand(Asym*A*particular(3, 1, L)/H**2 + Bsym*A*particular(3, 1, 1)/H**2), A),
        'symbols': (Asym, Bsym)}
    # consistency: the general literal rule with coef = ln(a a') equals the L formula, for each structure
    lnaa = sp.log(a_of(eta)) + sp.log(a_of(etap))
    u0t = sp.exp(-sp.I*k*eta)
    chk = {}
    for s_ in ('box2', 'H2box', 'H4', 'lap', 'd0box', 'd0'):
        lit = apply_literal(s_, lnaa, u0t, inputs)
        Lf = sp.log(a_of(eta))*structure(s_, u0t, inputs) + structure(s_, sp.log(a_of(eta))*u0t, inputs)
        chk[s_] = sp.simplify(sp.expand(lit - Lf)) == 0
    out['literal_rule_selfcheck'] = chk
    out['sk'] = sk_relations()
    out['sk_pm_rule'] = {'sign': inputs['sk_pm_sign'], 'local_terms': inputs['sk_pm_local']}
    return out


# ---------------------------------------------------------------------------------------------
# sequential pass: late-time effect of each local structure, printed-input step reference, corrected outputs
# ---------------------------------------------------------------------------------------------
def late_effect_table(cs=(1, 3)):
    """Late-time effect of a UNIT coefficient of each local structure of C (43) (inside i kappa^2 a^2 (...) delta^4),
    without and with a factor ln(aa') (literal reading L):  the late-time source Q (powers of a) and the non-falling
    sqrt(2k) u~1 for the operators d_t^2 + c H d_t (+ k^2/a^2), c in cs.  For G05/G09/G12: any further local term
    is propagated by linearity from this table."""
    out = {}
    base = dict(INPUTS)
    base['c_override'] = None
    for s in STRUCTS:
        for withlog in (False, True):
            inp = dict(base)
            inp['local_A'] = {} if withlog else {s: sp.Integer(1)}
            inp['local_B'] = {s: sp.Integer(1)} if withlog else {}
            Ql = split_powers(to_late(local_source_Q(inp, 'L')))
            u1s = {c: late_u1_local(inp, 'L', c)[1] for c in cs}
            out[(s, withlog)] = {'Q_late': {n: sp.factor(v) for n, v in Ql.items() if v != 0}, 'u1': u1s}
    return out


def paper_bracket(u1):
    """u~_local ~ (1/sqrt(2k)) {1 - kappa^2 H^2/(2^4 pi^2) [bracket]}  with  Delta c3 = Delta_c3hat/(16 pi^2):
    bracket = -u1/(H^2 eps),  u1 = sqrt(2k) u~1 (non-falling part)."""
    Dc3hat = sp.Symbol('Delta_c3hat', real=True)
    return sp.collect(sp.expand(-u1.subs(Dc3, eps*Dc3hat)/(H**2*eps)), L), Dc3hat


def step_reference():
    """The printed-input step (reference for NEW errors of Paper C's step): the late-time local correction from the
    printed C (43) with the correct step (V0), and the input variants that reproduce the printed (44).
    Returns {name: bracket} in the paper form."""
    out = {}
    for c in (1, 3):
        out['V0 printed inputs, c=%d' % c] = paper_bracket(late_u1_local(INPUTS, 'L', c)[1])[0]
    v3 = dict(INPUTS)
    v3['local_B'] = dict(INPUTS['local_B'])
    v3['local_B']['H4'] = 0                              # the term -6 ln(aa') H^4 dropped
    for c in (1, 3):
        out['V3 V0 without -6 ln(aa\') H^4, c=%d' % c] = paper_bracket(late_u1_local(v3, 'L', c)[1])[0]
    v4 = dict(v3)
    v4['local_prefactor'] = -1                           # opposite sign of the local self-mass
    for c in (1, 3):
        out['V4 V3 with reversed sign, c=%d' % c] = paper_bracket(late_u1_local(v4, 'L', c)[1])[0]
    for rd in ('S', 'R'):
        out['V4 with reading %s, c=1' % rd] = paper_bracket(late_u1_local(v4, rd, 1)[1])[0]
    v6 = dict(INPUTS)
    v6['local_B'] = {}                                   # all ln(aa') terms dropped
    out['V6 V0 without any ln(aa\') term, c=1'] = paper_bracket(late_u1_local(v6, 'L', 1)[1])[0]
    return out


def corrected_outputs():
    """T29 corrected outputs (sequential pass): every target recomputed from corrected_inputs.VARIANTS."""
    from corrected_inputs import VARIANTS, D7_R2, D9_R2, h2, h3, h4
    ci = VARIANTS['corrected']
    res = assemble(ci)
    out = {}
    c2, c1, c0 = res['t_operator']
    out['operator_rescaled'] = '[d_t^2 + %s H d_t + k^2/a^2] u~1 = %s int deta\' u~0 int d^3x\' M~^2_1 e^{ik.(x\'-x)}' \
        % (c1, sp.simplify(to_late(res['t_source_prefactor'])))
    out['operator_physical'] = '[d_t^2 + 3H d_t + 2H^2 + k^2/a^2] u1 = -a^-4 int deta\' u0 int d^3x\' M^2_1 e^{ik.(x\'-x)},' \
                               ' u = u~/a, M^2 = aa\' M~^2 (D = 4); general D: friction (D-1)H, mass xi R = D(D-2)H^2/4'
    out['rules_c1'] = res['particular']['c=1']
    out['rules_c3'] = res['particular']['c=3']
    out['growing_sources'] = res['growing_combination']
    Q = sp.expand(to_late(res['local_Q']))
    out['local_Q'] = sp.collect(Q, [A, L])
    out['local_Q_late'] = res['local_Q_late']
    out['u1_c1'] = late_u1_local(ci, 'L', 1)[1]
    out['u1_c3'] = late_u1_local(ci, 'L', 3)[1]
    out['bracket_c1'], Dc3hat = paper_bracket(out['u1_c1'])
    out['bracket_c3'] = paper_bracket(out['u1_c3'])[0]
    out['Delta_c3hat'] = Dc3hat
    # variants
    for nm in ('corrected_R2_bookkeeping', 'corrected_with_A_Lhidden', 'corrected_4pt_absorbed',
               'corrected_printed_Dc_structure'):
        vq = sp.expand(to_late(local_source_Q(VARIANTS[nm], 'L')))
        out['Q_' + nm] = sp.collect(vq, [A, L])
        out['bracket_' + nm] = paper_bracket(late_u1_local(VARIANTS[nm], 'L', 1)[1])[0]
    # exact exponent for the constant mass term (all non-falling local content is S3)
    mu = sp.Symbol('mu', positive=True)
    out['exact_exponent'] = 'u~ ~ a^(nu - 1/2), nu = sqrt(1/4 + mu), mu = kappa^2 H^2 (Delta c3 + 2/(4 pi)^2) ' \
                            '[+ h3/(4 pi)^2]: first order mu ln a (coefficient 1 = derived operator)'
    out['exact_exponent_series'] = sp.series(sp.sqrt(sp.Rational(1, 4) + mu) - sp.Rational(1, 2), mu, 0, 3).removeO()
    out['mass_shift_physical'] = 'delta m^2 = -kappa^2 H^4 (Delta c3 + 2/(4 pi)^2 [+ h3/(4 pi)^2]) (de Sitter invariant)'
    out['u_local_rescaled'] = '(1/sqrt(2k)) {1 + kappa^2 H^2/(2^4 pi^2) (Delta_c3hat + 2) ln a},  Delta_c3hat = 16 pi^2 ' \
                              'Delta c3 (arbitrary)'
    out['u_local_physical'] = '(1/(a sqrt(2k))) {1 + (G H^2/pi) (Delta_c3hat + 2) ln a}  (u = u~/a, kappa^2 = 16 pi G)'
    out['sk_rule'] = '-iM~^2_{+-}(x;x\') = -[nonlocal part of -iM~^2_{++}]_{y -> y_{+-}}, no delta^4 terms; ' \
                     'M~^2_ret = M~^2_{++} + M~^2_{+-} real and retarded; local terms only in M~^2_{++}'
    out['physical_frame_eq'] = 'a^D (Box - xi R) phi - int deta\' int d^{D-1}x\' (aa\')^{(D-2)/2} ' \
                               '{M~^2_{++} + M~^2_{+-}} phi\' = 0  (= a^{(D-2)/2} x C (20))'
    out['A133_corrected'] = 'u0 = e^{ik eta_i} exp[-ik int_{t_i}^t dt\'/a(t\')]/(a sqrt(2k)) (positive frequency) = B (2)'
    out['R2_extras'] = (D7_R2, D9_R2)
    out['A_Lhidden_symbols'] = (h2, h3, h4)
    return out


if __name__ == '__main__':
    import time
    t0 = time.time()
    res = assemble()
    print('T29 derived targets (inputs: printed_inputs.INPUTS, log_reading = %s)' % INPUTS['log_reading'])
    print('-' * 100)
    print('C (23) tree mode u~0 =', res['tree_mode'], '   Wronskian u u*\' - u\' u* =', res['tree_wronskian'])
    print('footnote 1: R~_0 =', res['R0_flat'])
    c2, c1, c0 = res['t_operator']
    print('C (27) derived operator on u~1:  %s d_t^2 + (%s) H d_t + (%s);  source prefactor %s'
          % (c2, c1, sp.simplify(to_late(c0)), sp.simplify(to_late(res['t_source_prefactor']))))
    fd = res['frame_D']
    print('general D: rescaled bracket =', fd['rescaled_bracket'])
    print('           original bracket =', fd['original_bracket'])
    print('           identity a^p:', fd['identity_ok'], '; xi R = p(p+1)H^2:', fd['xiR_equals_p(p+1)H^2'],
          '; friction (D-1) =', fd['friction_original'], '; mass =', fd['mass_original'])
    print('conformal identity ratio [orig op on a^{-(D-2)/2} F]/[flat op on F] =', conformal_identity_D())
    for key, tab in res['particular'].items():
        print('particular solutions, operator d_t^2 + %s H d_t:' % key.split('=')[1])
        for lab, eq, n, P in SOURCES_28_33:
            print('   %-8s %s  ->  u~1 = Constant + %s' % (lab, eq, tab[lab]))
    print('local source Q(eta) per u~0 (reading %s):' % INPUTS['log_reading'])
    print('   ', sp.collect(sp.expand(to_late(res['local_Q'])), [A, L]))
    print('late-time powers:', {n: sp.factor(v) for n, v in res['local_Q_late'].items()})
    print('u~1 non-falling (x 1/sqrt(2k)), operator c =', res['c_used'], ':', res['local_u1'])
    for rd in ('L', 'S', 'R'):
        for cc in (1, 3):
            _, u1 = late_u1_local(INPUTS, reading=rd, c=cc)
            print('   reading %s, c=%d : u~1 -> (1/sqrt(2k)) [%s]' % (rd, cc, sp.collect(u1, L)))
    print('u~_local ~ (1/sqrt(2k)) {1 - kappa^2 H^2/(2^4 pi^2) [%s]},  Delta c3 = Delta_c3hat/(16 pi^2)'
          % res['u_local_paper_form'])
    gc = res['growing_combination']
    for key in [kk for kk in gc if kk != 'symbols']:
        print('growing sources A a ln a + B a, operator %s:  u~1 -> %s' % (key, gc[key]))
    print('literal rule (normal-ordered) = L formula for ln(aa\'):', res['literal_rule_selfcheck'])
    sk = res['sk']
    print('SK y polarities:', {kk: sp.factor(v) for kk, v in sk['y'].items()})
    for kk in list(sk)[1:]:
        print('  ', kk, '=', sk[kk])
    print('SK +- rule: sign', res['sk_pm_rule']['sign'], ', local terms', res['sk_pm_rule']['local_terms'])
    print()
    print('=' * 100)
    print('SEQUENTIAL PASS')
    print('=' * 100)
    print('(I) printed-input step (reference for NEW errors); paper form  u~_local ~ (1/sqrt(2k)){1 - kappa^2 H^2/'
          '(2^4 pi^2) [bracket]}:')
    for nm, br in step_reference().items():
        print('   %-48s bracket = %s' % (nm, br))
    print('   printed C (44)                                   bracket = (Delta c4 - 3/4)*L')
    print('(II) corrected inputs (corrected_inputs.VARIANTS):')
    co = corrected_outputs()
    print('   operator: ', co['operator_rescaled'])
    print('   physical: ', co['operator_physical'])
    print('   local source Q (per u~0):', co['local_Q'])
    print('   late-time powers of Q   :', {n: sp.factor(v) for n, v in co['local_Q_late'].items() if v != 0})
    print('   sqrt(2k) u~1 non-falling: c=1:', co['u1_c1'], ';  c=3 (printed operator):', co['u1_c3'])
    print('   paper-form bracket      : c=1:', co['bracket_c1'], ';  c=3:', co['bracket_c3'])
    for nm in ('corrected_R2_bookkeeping', 'corrected_with_A_Lhidden', 'corrected_4pt_absorbed',
               'corrected_printed_Dc_structure'):
        print('   variant %-32s Q = %s' % (nm, co['Q_' + nm]))
        print('   %-40s bracket(c=1) = %s' % ('', co['bracket_' + nm]))
    print('   exact exponent:', co['exact_exponent'], '; nu - 1/2 =', co['exact_exponent_series'])
    print('   u~_local (rescaled):', co['u_local_rescaled'])
    print('   u_local (physical)  :', co['u_local_physical'])
    print('   mass shift          :', co['mass_shift_physical'])
    print('(III) late-time effect of a unit coefficient of each local structure (reading L for ln(aa\')):')
    tab = late_effect_table()
    for (s, wl), v in tab.items():
        print('   %-24s %-9s Q_late = %-60s | sqrt(2k) u~1: c=1 %s ; c=3 %s'
              % (STRUCT_LABEL[s], 'ln(aa\')x' if wl else '', v['Q_late'], v['u1'][1], v['u1'][3]))
    print('runtime %.1f s' % (time.time() - t0))
