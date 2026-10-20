"""common.py -- shared helpers for task T13 (Paper B, kinetic 4-point contribution).

Purpose
    Small, self-contained toolkit used by the T13 scripts:
      (1) an exact symbolic tensor algebra in general D for tensors built from
          etabar_{mu nu} and u_mu = delta^0_mu (contraction with eta^{mu nu});
      (2) explicit-component builders of the tensor factors T^A, T^B, T^C of
          Paper B (42)-(44) at integer D;
      (3) local kernels K(x;x') = sum c(x) d^alpha delta^D(x-x') [optionally
          times ln(a a')] represented by their action on a test function f(x');
      (4) the formal adjoint (x <-> x' transpose) of such a kernel;
      (5) Laurent expansion in eps = D - 4 of coefficient dictionaries.

Equations used
    Paper B (30) (bars), (42)-(44) (tensor factors), (55) (de Sitter Box),
    a = -1/(H eta) from (4).  No target equation is used here.

Method
    Pure SymPy.  Distributions are tested on smooth test functions:
      int d^Dx' g(x,x') [c(x) d_x^alpha delta^D(x-x')] f(x')
          = c(x) [d_{x'}^alpha (g(x,x') f(x'))]_{x'=x}
    (integration by parts, d_x delta(x-x') = -d_{x'} delta(x-x')).  For
    g = ln(a a') = ln a(eta) + ln a(eta') this gives c(x)[L d^alpha f + d^alpha(L f)].

Runtime
    imported by the other scripts (no output of its own).
"""
import itertools
import sympy as sp

I = sp.I
R = sp.Rational
D = sp.Symbol('D')
H = sp.Symbol('H', positive=True)
t = sp.Symbol('t', negative=True)           # conformal time eta < 0
x1 = sp.Symbol('x1', real=True)
eps = sp.Symbol('epsilon')                  # D = 4 + eps

a_t = sp.Function('a')(t)                   # scale factor; a' = H a^2 (a = -1/(H eta), Paper B (4))
L_t = sp.log(a_t)                           # ln a(eta), kept unexpanded
A_sym = sp.Symbol('A_', positive=True)      # stands for a(t) after evaluation
L_sym = sp.Symbol('L_')                     # stands for ln a(t) after evaluation


def ev(expr):
    """impose a' = H a^2 (hence a'' = 2 H^2 a^3, a''' = 6 H^3 a^4) on an expression."""
    expr = sp.sympify(expr).doit()
    expr = expr.subs(sp.Derivative(a_t, (t, 3)), 6*H**3*a_t**4)
    expr = expr.subs(sp.Derivative(a_t, (t, 2)), 2*H**2*a_t**3)
    expr = expr.subs(sp.Derivative(a_t, t), H*a_t**2)
    return sp.expand(expr)


def to_symbols(expr):
    """replace ln a(t) -> L_ and a(t) -> A_ (after ev)."""
    return sp.expand(ev(expr).subs(L_t, L_sym).subs(a_t, A_sym))


# ----------------------------------------------------------------------------
# (1) exact symbolic tensor algebra in general D
# ----------------------------------------------------------------------------
# A term is (coeff, factors); factors is a tuple of ('e', i, j) = etabar_{ij} or
# ('u', i) = u_i = delta^0_i, all indices lowered.  An expression is a list of terms.
# Contraction of two lower slots p, q with eta^{pq}:
#   etabar_{pq}                -> (D-1)
#   etabar_{pa} etabar_{qb}    -> etabar_{ab}
#   etabar_{pa} u_q, u_p etabar_{qb} -> 0
#   u_p u_q                    -> eta^{00} = -1
def E(i, j):
    return ('e',) + tuple(sorted((i, j)))


def U(i):
    return ('u', i)


def tprod(*exprs):
    out = [(sp.Integer(1), tuple())]
    for ex in exprs:
        out = [(c1*c2, f1 + f2) for (c1, f1) in out for (c2, f2) in ex]
    return out


def tadd(*exprs):
    out = []
    for ex in exprs:
        out += ex
    return out


def tscale(c, ex):
    return [(c*cc, f) for (cc, f) in ex]


def _contract_term(coef, facs, p, q):
    facs = list(facs)
    ip = [n for n, F in enumerate(facs) if p in F[1:]]
    iq = [n for n, F in enumerate(facs) if q in F[1:]]
    assert len(ip) == 1 and len(iq) == 1, (p, q, facs)
    ip, iq = ip[0], iq[0]
    Fp, Fq = facs[ip], facs[iq]
    if ip == iq:                                   # etabar_{pq}
        assert Fp[0] == 'e'
        del facs[ip]
        return coef*(D - 1), tuple(facs)
    if Fp[0] == 'e' and Fq[0] == 'e':
        a_ = Fp[1] if Fp[2] == p else Fp[2]
        b_ = Fq[1] if Fq[2] == q else Fq[2]
        new = [F for n, F in enumerate(facs) if n not in (ip, iq)] + [E(a_, b_)]
        return coef, tuple(new)
    if Fp[0] == 'u' and Fq[0] == 'u':
        new = [F for n, F in enumerate(facs) if n not in (ip, iq)]
        return -coef, tuple(new)
    return sp.Integer(0), tuple()                  # etabar . u = 0


def contract(ex, p, q):
    out = []
    for c, f in ex:
        c2, f2 = _contract_term(c, f, p, q)
        if c2 != 0:
            out.append((c2, f2))
    return out


def canon2(ex, i, j):
    """reduce a tensor with two free lower indices i, j to (coef of etabar_ij, coef of u_i u_j)."""
    ce, cu = sp.Integer(0), sp.Integer(0)
    for c, f in ex:
        fs = sorted(f)
        if fs == [E(i, j)]:
            ce += c
        elif fs == sorted([U(i), U(j)]):
            cu += c
        else:
            raise ValueError(f)
    return sp.simplify(ce), sp.simplify(cu)


def canon0(ex):
    s = sp.Integer(0)
    for c, f in ex:
        assert f == tuple(), f
        s += c
    return sp.simplify(s)


def tensors_symbolic(Dsym=D, tA=(2, None), tB=-4, tC=(None, None)):
    """T^A, T^B, T^C of Paper B (42)-(44) with indices (m,n,r,s) as symbolic-D expressions.

    tA = (cA1, cA2): [T^A] = cA1 etabar_{m(r} etabar_{s)n} + cA2 etabar_{mn} etabar_{rs}
                     (printed: cA1 = 2, cA2 = -2/(D-3));
    tB : [T^B] = tB delta^0_{(m} etabar_{n)(r} delta^0_{s)}      (printed: -4);
    tC = (cC, cCu): [T^C] = cC [cCu u_m u_n + etabar_{mn}][cCu u_r u_s + etabar_{rs}]
                     (printed: cC = 2/((D-3)(D-2)), cCu = D-3).
    Symmetrisations have unit weight: X_(rs) = (X_rs + X_sr)/2.
    """
    cA1, cA2 = tA
    if cA2 is None:
        cA2 = -2/(Dsym - 3)
    cC, cCu = tC
    if cC is None:
        cC = 2/((Dsym - 3)*(Dsym - 2))
    if cCu is None:
        cCu = Dsym - 3
    m, n, r, s = 'm', 'n', 'r', 's'
    TA = tadd(tscale(cA1/2, [(1, (E(m, r), E(s, n)))]), tscale(cA1/2, [(1, (E(m, s), E(r, n)))]),
              tscale(cA2, [(1, (E(m, n), E(r, s)))]))
    TB = tscale(sp.Rational(tB, 4) if isinstance(tB, int) else tB/4,
                [(1, (U(m), E(n, r), U(s))), (1, (U(m), E(n, s), U(r))),
                 (1, (U(n), E(m, r), U(s))), (1, (U(n), E(m, s), U(r)))])
    fmn = [(cCu, (U(m), U(n))), (1, (E(m, n),))]
    frs = [(cCu, (U(r), U(s))), (1, (E(r, s),))]
    TC = tscale(cC, tprod(fmn, frs))
    return TA, TB, TC


def relabel(ex, mapping):
    out = []
    for c, f in ex:
        nf = []
        for F in f:
            if F[0] == 'e':
                nf.append(E(mapping.get(F[1], F[1]), mapping.get(F[2], F[2])))
            else:
                nf.append(U(mapping.get(F[1], F[1])))
        out.append((c, tuple(nf)))
    return out


# ----------------------------------------------------------------------------
# (2) explicit components at integer D
# ----------------------------------------------------------------------------
def components(Dn, tA=(2, None), tB=-4, tC=(None, None)):
    """explicit T^A, T^B, T^C (lower indices) as python functions of (m,n,r,s), integer D."""
    d = sp.Integer(Dn)
    eta = sp.diag(*([-1] + [1]*(Dn - 1)))
    u = [1] + [0]*(Dn - 1)
    eb = [[eta[i, j] + u[i]*u[j] for j in range(Dn)] for i in range(Dn)]
    cA1, cA2 = tA
    if cA2 is None:
        cA2 = -2/(d - 3)
    cC, cCu = tC
    if cC is None:
        cC = 2/((d - 3)*(d - 2))
    if cCu is None:
        cCu = d - 3

    def TA(m, n, r, s):
        return sp.Rational(1, 2)*cA1*(eb[m][r]*eb[s][n] + eb[m][s]*eb[r][n]) + cA2*eb[m][n]*eb[r][s]

    def TB(m, n, r, s):
        return sp.Rational(tB, 4)*(u[m]*eb[n][r]*u[s] + u[m]*eb[n][s]*u[r]
                                   + u[n]*eb[m][r]*u[s] + u[n]*eb[m][s]*u[r])

    def fT(m, n):
        return cCu*u[m]*u[n] + eb[m][n]

    def TC(m, n, r, s):
        return cC*fT(m, n)*fT(r, s)
    return eta, u, eb, TA, TB, TC


# ----------------------------------------------------------------------------
# (3) local kernels acting on a test function f(t, x1)  [nabla^2 -> d_x1^2]
# ----------------------------------------------------------------------------
f = sp.Function('f')(t, x1)


def lap(g):
    return sp.diff(g, x1, 2)


def d0(g):
    return sp.diff(g, t)


def flat_box(g):                      # d^mu d_mu = -d_0^2 + nabla^2   (Paper B (56))
    return -d0(d0(g)) + lap(g)


def a2Box(g, Dsym=D):                 # a^2 Box = -d_0^2 - (D-2) H a d_0 + nabla^2   (Paper B (55))
    return -d0(d0(g)) - (Dsym - 2)*H*a_t*d0(g) + lap(g)


def sym_ln(op, g=f):
    """action of ln(a a') [op delta^D(x-x')] on g, op with coefficients in front:
       L op(g) + op(L g)."""
    return L_t*op(g) + op(L_t*g)


MONOS = None


def monomials(g=f):
    return [g, d0(g), d0(d0(g)), lap(g)]


def coeffs(expr, g=f):
    """coefficients of g, g_t, g_tt, nabla^2 g in a linear expression (checks completeness).
       a' = H a^2 is imposed; coefficients are returned in terms of A_ = a(t), L_ = ln a(t)."""
    expr = ev(expr)
    mons = [d0(d0(g)), lap(g), d0(g), g]
    syms = sp.symbols('M_tt M_xx M_t M_0')
    sub = list(zip(mons, syms))
    e2 = expr
    for mterm, sy in sub:                 # highest derivatives first
        e2 = e2.subs(mterm, sy)
    e2 = sp.expand(sp.powsimp(sp.expand(e2), force=True))
    out = {}
    for sy in syms:
        out[str(sy)] = sp.expand(e2.coeff(sy))
    rest = sp.simplify(sp.powsimp(sp.expand(e2 - sum(out[str(sy)]*sy for sy in syms)), force=True))
    assert rest == 0, rest
    return {kk: sp.expand(vv.subs(L_t, L_sym).subs(a_t, A_sym)) for kk, vv in out.items()}


# ----------------------------------------------------------------------------
# (4) formal adjoint (transpose kernel) of an operator c_tt d_0^2 + c_xx lap + c_t d_0 + c_0
# ----------------------------------------------------------------------------
def from_symbols(e):
    return sp.sympify(e).subs(L_sym, L_t).subs(A_sym, a_t)


def adjoint_action(cdict, g=f):
    """O^T g = d_0^2(c_tt g) + lap(c_xx g) - d_0(c_t g) + c_0 g  (coefficients depend on t only)."""
    cd = {kk: from_symbols(vv) for kk, vv in cdict.items()}
    return (d0(d0(cd['M_tt']*g)) + lap(cd['M_xx']*g) - d0(cd['M_t']*g) + cd['M_0']*g)


def is_symmetric(expr, g=f):
    c = coeffs(expr, g)
    dif = coeffs(adjoint_action(c, g) - expr, g)
    ok = all(sp.simplify(v) == 0 for v in dif.values())
    return ok, dif


# ----------------------------------------------------------------------------
# (5) Laurent expansion in eps = D - 4
# ----------------------------------------------------------------------------
Pc = sp.Symbol('Pc')    # stands for pi*cot(pi*D/2)


def laurent(expr, order=1):
    """series of expr in eps = D-4 up to and including eps^(order-1) (default: pole + finite)."""
    e = expr.subs(Pc, sp.pi*sp.cot(sp.pi*D/2)).subs(D, 4 + eps)
    s = sp.series(e, eps, 0, order).removeO()
    return sp.expand(sp.simplify(s))


def laurent_parts(expr):
    s = laurent(expr, 1)
    pole = sp.simplify(s.coeff(eps, -1))
    fin = sp.simplify(s.coeff(eps, 0))
    return pole, fin


def laurent_op(expr, g=f):
    """pole and finite parts (in eps = D-4) of the coefficients of g_tt, lap g, g_t, g of a kernel
       acting on g; Pc -> pi cot(pi D/2), a^{D/2+n} -> a^{2+n} exp((D-4) ln a / 2)."""
    cs = coeffs(sp.expand(expr), g)
    out = {}
    for kk, v in cs.items():
        v = v.subs(Pc, sp.pi*sp.cot(sp.pi*D/2)).subs(D, 4 + eps)
        v = v.replace(lambda e: e.is_Pow and e.base == A_sym and e.exp.has(eps),
                      lambda e: A_sym**(e.exp.subs(eps, 0))*sp.exp((e.exp - e.exp.subs(eps, 0))*L_sym))
        s = sp.series(v, eps, 0, 1).removeO()
        out[kk] = (sp.factor(sp.simplify(s.coeff(eps, -1))), sp.expand(sp.simplify(s.coeff(eps, 0))))
    return out


def op_from(cdict, g=f):
    """rebuild the action on g from a coefficient dictionary {M_tt, M_xx, M_t, M_0} (in A_, L_)."""
    cd = {kk: from_symbols(vv) for kk, vv in cdict.items()}
    return cd['M_tt']*d0(d0(g)) + cd['M_xx']*lap(g) + cd['M_t']*d0(g) + cd['M_0']*g
