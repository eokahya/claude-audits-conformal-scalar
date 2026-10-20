"""gmpw115.py -- task E helper: GMPW's renormalized self-mass (115) as the source of the one-loop mode equation,
exactly in k (no simplification (54), no k-expansion).

Purpose
    Build the right-hand side of the rescaled-frame mode equation for the complete (115) of D. Glavan, S. P. Miao,
    T. Prokopec, R. P. Woodard, Phys. Rev. D 101, 106016 (2020) (GMPW): its three nonlocal terms T1, T2, T3 and
    its local terms (the alpha, beta, gamma structures with their ln(aa') weights, and delta_fin).
    Post-audit material: GMPW was not used during the audit.

Conventions (e_inputs.py)
    H = 1, eta = -1/a, memory integral from eta_i = -1 (a = 1), tree mode u~0 = u0 U(eta), U = exp(-i k eta),
    u0 = 1/sqrt(2k).  Conformal-time equation  (d_eta^2 + k^2) u~1 = Sigma(eta),
        Sigma e^{ik.x} = - int d^4x' M~^2_ret(x;x') u~0(eta') e^{ik.x'},   M~^2_ret = i [T_{++} - T_{+-}],
    T = -iM~^2_{++} (nonlocal part) and all local terms in M~^2_{++} (GMPW (119); audit K17).
    Sigma is given in units kappa^2 u0/(16 pi^2); the physical-time source of the audit (T33, G12) is R = eta^2 Sigma
    (units kappa^2 u0 H^4/(4pi)^2).  Hatted constants: gh = 16 pi^2 gamma_fin, dh = 16 pi^2 delta_fin (likewise
    alpha, beta); ell = ln(4 mu^2/H^2).

Nonlocal terms (derived in the task-E notes in README.md; checked in check_E2_glavan.py)
    Retarded spatial Fourier transforms (audit T33/G12):  int d^3r e^{ik.r} i[f_{++} - f_{+-}]
        = 4 pi^2 Lam_mu(D)          for f = ln(mu^2 Dx^2)/Dx^2,   Lam_mu(D) = int_0^D dr cos(kr) ln(mu^2(D^2-r^2)),
        = 4 pi^2 sin(kD)/k          for f = 1/Dx^2,
    D = eta - eta' > 0; P = d_D^2 + k^2 is the image of -d^2; P Lam = 2 cos(kD)/D; Lam_mu = Lam_{1/2} + ell sin(kD)/k.
    With J[g](eta) = int_{eta_i}^{eta} d eta' g(eta') Lam_{1/2}(eta - eta'):
        T2:  Sigma_2 = (1/6)(19 P^2 J[U] - 18 k^2 P J[U]) - 3 ell k^2 U
        T3:  Sigma_3 = -2 k^2 P J[U] - 4 k^2 U                       (mu = H/2 for ln(H^2 Dx^2/4); '+1' -> -4 k^2 U)
        T1:  Sigma_1 = (1/6) P_eta{ eta [P^2 J[eta' U] - 2 d_eta P J[U]] }                    (B-form: operators pulled out)
                     = -(1/3) P_eta [ (d_eta' q + i k q) U(eta') ]_{eta' = eta_i},  q = eta eta' cos(k(eta-eta'))/(eta-eta')
                                                                                       (A-form: d'^2 integrated by parts)
    P^n J[.] is evaluated with the audit's E-route (g12_flat.py, unchanged copy of code/G12): only initial-time
    boundary terms survive (P U = 0, P^2(eta U) = 0), so Sigma_nl is smooth at eta = 0 and R_nl = O(1/a^2).

Local terms of (115) (Sigma_loc, derived two ways in local_sources())
    Sigma_loc / U = -dh a^2 - (19/3) i k a - (10 ln a + gh) k^2;   alpha_fin, beta_fin and the alpha ln(aa') term give 0.

Main functions
    sigma1_A(), sigma1_B(), sigma2(), sigma3(), sigma_nl()     sympy expressions in eta, k, L0, L1 (= Lam_{1/2}(T),
                                                               Lam'_{1/2}(T), T = eta - eta_i) and ell
    local_sources()            dict: the source s = Sigma/U of every local structure of (115), two methods
    sigma_loc(a, k)            Sigma_loc / U as a sympy expression in a (symbols dh, gh)
    series_coeffs(expr, N, M, lam)   {(m, n): coefficient of a^-m k^n} of R = eta^2 expr (exact, rationals and ell)
    sigma_nl_num(eta, k, ell)  numerical Sigma_nl (mpmath; Lam_{1/2} in closed form, g12_flat.Lam_closed)
    sigma_flat_num(eta, k)     numerical audit flat-representation source Sigma = S/16 (g12_flat.S_num, mu = 1/2)
Expected result: no output when imported.  Import < 1 s; building sigma_nl() ~ 1 s.
"""
import sympy as sp
import mpmath as mp
import g12_flat as F

R = sp.Rational
k, eta, L0, L1, ell = F.k, F.eta, F.L0, F.L1, F.ell
ETA_I = F.ETA_I
T = F.T
U = sp.exp(-sp.I*k*eta)
ah, bh, gh, dh = sp.symbols('alphahat betahat gammahat deltahat', real=True)
a = sp.Symbol('a', positive=True)


def P(f):
    """P f = f'' + k^2 f with the E-route total derivative (Fourier image of -d^2 acting on e^{ik.x} f(eta))"""
    return sp.expand(F.D(F.D(f)) + k**2*f)


def PnJ(j, n):
    """P^n J[eta'^j U] (g12_flat.PnJ returns e^{+ik eta} times it); L0, L1 stand for Lam(T), Lam'(T)"""
    return sp.expand(sp.exp(-sp.I*k*eta)*F.PnJ(j, n))


_cache = {}


def sigma1_B():
    if 'S1B' not in _cache:
        _cache['S1B'] = sp.expand(R(1, 6)*P(eta*(PnJ(1, 2) - 2*F.D(PnJ(0, 1)))))
    return _cache['S1B']


def sigma1_A():
    if 'S1A' not in _cache:
        ep = sp.Symbol('etap')
        q = eta*ep*sp.cos(k*(eta - ep))/(eta - ep)
        b = ((sp.diff(q, ep) + sp.I*k*q)*sp.exp(-sp.I*k*ep)).subs(ep, ETA_I)
        _cache['S1A'] = sp.expand(-R(1, 3)*(sp.diff(b, eta, 2) + k**2*b))
    return _cache['S1A']


def sigma2():
    return sp.expand(R(1, 6)*(19*PnJ(0, 2) - 18*k**2*PnJ(0, 1)) - 3*ell*k**2*U)


def sigma3():
    return sp.expand(-2*k**2*PnJ(0, 1) - 4*k**2*U)


def sigma_nl():
    if 'nl' not in _cache:
        _cache['nl'] = sp.expand(sigma1_A() + sigma2() + sigma3())
    return _cache['nl']


# --------------------------------------------------------------------------------------------- local terms
def local_sources():
    """Source s = Sigma/U (units kappa^2/(16 pi^2), H = 1) of each local structure of GMPW (115) on the tree mode
    g(x') = exp(-i k eta' + i k x1').  A printed term  c Op{ w(x,x') i delta^4 }  in -iM~^2 gives M~^2 = -c Op{w delta}
    and Sigma = c * int d^4x' Op{w delta^4} g(x').  Two independent evaluations:
      method 'pull'   : x'-derivatives integrated by parts onto g, x-derivatives pulled out of the x' integral;
      method 'leibniz': the operator is expanded by the product rule into (derivatives of w) x (derivatives of delta);
                        each x-derivative of delta is traded for an x'-derivative and moved onto F(x,x') g(x'),
                        int F (d^alpha_x delta) g = [d'^alpha (F g)]_{x'=x}.
    Returns {label: (s_pull, s_leibniz)} as functions of the symbol a."""
    t, tp, x, xp = sp.symbols('t tp x xp', real=True)            # eta, eta', x1, x1'
    av, apv = -1/t, -1/tp
    g = sp.exp(-sp.I*k*tp + sp.I*k*xp)
    gx = g.subs({tp: t, xp: x})
    la = sp.log(av*apv)
    pi = sp.pi
    # (label, prefactor c in units kappa^2 H^n, weight w(x,x'), operator kind)
    terms = [('alpha ln(aa\')', 1, la/(96*pi**2)/(av*apv), 'dd'), ('alpha_fin', 1, -(ah/(16*pi**2))/(av*apv), 'dd'),
             ('beta ln(aa\')', 1, 19*la/(96*pi**2), 'dp'), ('beta_fin', 1, bh/(16*pi**2), 'dp'),
             ('gamma ln(aa\')', -1, 5*la/(16*pi**2), 'gg'), ('gamma_fin', -1, gh/(16*pi**2), 'gg'),
             ('delta_fin', -1, dh/(16*pi**2)*av**2, 'id')]
    d2 = lambda f, u, y: -sp.diff(f, u, 2) + sp.diff(f, y, 2)
    out = {}
    for lab, c, w, kind in terms:
        # ---- method 'pull'
        wxx = sp.simplify(w.subs(tp, t))
        if kind == 'dd':       # d^2 d'^2 {w delta}: d^2_x [ w(x,x) d^2 g ]  (d'^2 g = 0 integrates to 0 term)
            pull = d2(wxx*d2(gx, t, x), t, x)
        elif kind == 'dp':     # d.d' {w delta}:  -d_mu [ w(x,x) d^mu g ],  d^0 = -d_0
            pull = -(-sp.diff(wxx*sp.diff(gx, t), t) + sp.diff(wxx*sp.diff(gx, x), x))
        elif kind == 'gg':     # grad.grad' {w delta}: -grad.[ w(x,x) grad g ]
            pull = -sp.diff(wxx*sp.diff(gx, x), x)
        else:                  # a^2 delta
            pull = wxx*gx
        # ---- method 'leibniz': terms (F(t,tp), n_t, n_x) = F * d_t^n_t d_x^n_x delta, product rule applied
        #      explicitly (d_tp delta = -d_t delta, d_xp delta = -d_x delta; w does not depend on x, x')
        def apply(ops, terms0):
            res = terms0
            for op in ops:
                new_terms = []
                for (Fx, nt, nx) in res:
                    if op == 't':
                        new_terms += [(sp.diff(Fx, t), nt, nx), (Fx, nt + 1, nx)]
                    elif op == 'tp':
                        new_terms += [(sp.diff(Fx, tp), nt, nx), (-Fx, nt + 1, nx)]
                    elif op == 'x':
                        new_terms += [(Fx, nt, nx + 1)]
                    elif op == 'xp':
                        new_terms += [(-Fx, nt, nx + 1)]
                res = new_terms
            return res

        def contact(Fx, nt, nx):
            # int d^4x' F (d_t^nt d_x^nx delta) g(x') = [d_tp^nt d_xp^nx (F g)]_{x' = x}
            e = Fx*g
            if nt:
                e = sp.diff(e, tp, nt)
            if nx:
                e = sp.diff(e, xp, nx)
            return e.subs({tp: t, xp: x})
        base = [(w, 0, 0)]
        if kind == 'dd':      # (-d_t^2 + d_x^2)(-d_tp^2 + d_xp^2)
            inner = [(-Fx, nt, nx) for (Fx, nt, nx) in apply(['tp', 'tp'], base)] + apply(['xp', 'xp'], base)
            terms_ = ([(-Fx, nt, nx) for (Fx, nt, nx) in apply(['t', 't'], inner)] + apply(['x', 'x'], inner))
        elif kind == 'dp':    # -d_t d_tp + d_x d_xp
            terms_ = ([(-Fx, nt, nx) for (Fx, nt, nx) in apply(['tp', 't'], base)] + apply(['xp', 'x'], base))
        elif kind == 'gg':    # d_x d_xp
            terms_ = apply(['xp', 'x'], base)
        else:
            terms_ = base
        leib = sum(contact(Fx, nt, nx) for (Fx, nt, nx) in terms_)
        s_pull = sp.simplify(16*pi**2*c*pull/gx)
        s_leib = sp.simplify(16*pi**2*c*leib/gx)
        to_a = lambda e: sp.expand(sp.expand_log(sp.simplify(e.subs(t, -1/a)), force=True))
        out[lab] = (to_a(s_pull), to_a(s_leib))
    return out


def sigma_loc(av=a, kv=k):
    """Sigma_loc / U of (115), from local_sources() (method 'pull'), as an expression in a (symbols dh, gh)"""
    srcs = local_sources()
    return sp.expand(sum(v[0] for v in srcs.values()))


# --------------------------------------------------------------------------------------------- series
Dsym = sp.Symbol('D', positive=True)


def lam_series(N, with_ell):
    """Lam(D,k) = sum_m (-1)^m (kD)^(2m) D/(2m+1)! [ell + ln D^2 - 2 O_m] (T33 flat_rep.Lam_series)"""
    out = 0
    for m in range(N//2 + 1):
        Om = sum(R(1, 2*j + 1) for j in range(m + 1))
        out += (-1)**m*(k*Dsym)**(2*m)*Dsym/sp.factorial(2*m + 1)*((ell if with_ell else 0) + 2*sp.log(Dsym) - 2*Om)
    return out


def series_coeffs(expr, N, M, with_ell):
    """{(m, n): coefficient of a^-m k^n} of R = eta^2 expr; L0, L1 -> series of Lam (with or without ell)"""
    lam = lam_series(N + 4, with_ell)
    sub = {L0: lam.subs(Dsym, 1 + eta), L1: sp.diff(lam, Dsym).subs(Dsym, 1 + eta)}
    e = sp.expand(eta**2*expr.subs(sub))
    ser = sp.expand(sp.series(e, eta, 0, M + 1).removeO())
    out = {}
    for m in range(M + 1):
        cm = sp.expand(sp.series(sp.expand(ser.coeff(eta, m)), k, 0, N + 1).removeO())
        for n in range(N + 1):
            v = sp.simplify(cm.coeff(k, n))
            if v != 0:
                out[(m, n)] = sp.expand(v*(-1)**m)
    return out


# --------------------------------------------------------------------------------------------- numerics
_num = {}


def sigma_nl_num(ev, kv, ellv=0):
    """numerical Sigma_nl(eta, k) of GMPW (units kappa^2 u0/(16 pi^2)); Lam_{1/2} in closed form"""
    if 'f' not in _num:
        _num['f'] = sp.lambdify((eta, k, L0, L1, ell), sigma_nl(), modules='mpmath')
    Tv = mp.mpf(ev) - ETA_I
    return _num['f'](mp.mpf(ev), mp.mpf(kv), F.Lam_closed(Tv, kv), F.LamP_closed(Tv, kv), mp.mpf(ellv))


def sigma_flat_num(ev, kv):
    """numerical audit flat-representation source Sigma = S/16 (G12 E-route; mu = 1/2)"""
    return F.S_num('total', ev, kv)/16
