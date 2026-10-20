"""check_05_sequential.py -- T14 sequential pass: independent re-checks and classification with T10 / T13.

Purpose
    Code checks for the sequential pass of the T14 chapter (Secs. "Sequential pass", "Counterterm
    structure", "The logarithm piece of term 2"). This script shares no code with the other T14
    scripts: the contraction is redone by brute-force index sums, the local parts by momentum-space
    polynomial division and by a freshly written delta engine. It supplements the analytic derivation
    and does not replace it.

What is checked (Paper B = arXiv:1704.05880v3)
    (a) (62)-(63) from (21) and (42)-(44): -V^{mu nu} V'^{rho sigma} T^I_{mu nu rho sigma}, with
        V_{mu nu} = P_(mu Q_nu) - (1/2) eta_{mu nu} P.Q, by explicit index sums over exact rational
        numbers in D = 4, 5, 6 (3 random momentum sets each). It must equal the nine printed terms of
        (62) plus the crossed spatial pair -(P.Q')(Q.P') + (P.Q)(P'.Q'), which vanishes when the inner
        spatial derivatives satisfy d'_i = -d_i on i Delta_cf.
    (b) Delta content of terms 2, 8, 9 of (62) with CONSTANT coincident propagators A_c, B_c, C_c, in
        momentum space (d_mu -> i p_mu, i Delta_cf -> -i/p^2, p^2 = -p0^2 + |p|^2): polynomial division
        in p0 splits each term into a polynomial (local) part and a remainder with only |p|^2 in the
        numerator (the canonical nonlocal part). Local part = inner delta (the (60) delta, outer
        derivatives on delta) + outer delta content. Expected:
            term 2: inner i A_c (-d0^2) delta, outer -i A_c lap delta;  term 8: inner -i B_c lap delta,
            outer 0;  term 9: as term 2 with -C_C C_c.
    (c) A fresh canonical delta engine (G = i Delta_cf; G-terms with at most one time derivative;
        delta-terms with coefficients depending on eta only; reduction d0^2 G = lap G - i delta):
        (c1) the inner-delta local parts (64')-(66') in the dS basis; (c2) the outer-delta content of the
        paper's groups 1 and 2 of (64) (second line) in general D, = -(D(D-2)/4) H^2 a^2 i A_c delta,
        which equals the printed extra term of (64) only at D = 4; (c3) the printed +8 H^2 a^2 of (66).
    (d) The delta x k ln(aa') piece of term 2 (inner delta only), as a test-function identity, in the
        operator form 2 i C_A k {L [a^2 Box + (D-2) H a d0 - lap] - H a d0} delta and in the symmetric
        form i C_A k {ln(aa') [a^2 Box + (D-2) H a d0 - lap] + H^2 a^2} delta, where ln(aa') O delta acts
        as L O f + O(L f) (T13's convention), L = ln a(eta).
    (e) Complete local content of the logarithm contributions (terms 1-4 of (62) with i Delta_A ->
        k ln(aa')): i kappa^2 k {C_A [ln(aa') (d^2 - 2 lap) + H^2 a^2] + 2 ln(aa') lap} delta (symmetric
        form, d^2 = -d0^2 + lap). Added to T13's corrected finite 4-point terms
        i kappa^2 k {-D(D-1)/4 [ln(aa') d^2 + H^2 a^2] + D ln(aa') lap} delta (T13 corrected output 4)
        the sum is proportional to (D-4): it vanishes at D = 4 (observation for T15 / G08).
    (f) T10 row test and d_j shares (T10 basis S2 = H^2 a^2 Box, S3 = H^4 a^2, S4 = H^2 lap,
        S6 = H^3 a d0; -iM~^2 = i kappa^2 sum_j d_j S_j delta; units k/H^2) of the corrected local
        part (67'): d1 = d5 = 0, d6 = (D-2) d2 exactly in D. Laurent parts. The printed (67) (powers
        a^{D/2} read as a^2) passes the row test at the order printed. Sum with T13's corrected 4-point
        shares (T13 corrected output 5): the d2 and d6 poles cancel (observation for T23).

Expected result
    every comparison prints True; (e) prints a sum proportional to (D-4); (f) prints the shares
    d2 = -6/eps + 2, d6 = -12/eps - 2, d4 = 6/eps - 3/2, d3 = 0 and the kinetic local sums
    d2 = 11/2, d6 = 11, d4 = -2/eps - 7/2, d3 = -3.

Runtime
    about 15-30 s (sympy; single process).
"""
import random
from fractions import Fraction as Fr

import sympy as sp

I = sp.I
random.seed(1414)


def banner(s):
    print("== " + s + " ==")


# ---------------------------------------------------------------------------------------------
banner("(a) contraction (62)-(63) by brute-force index sums, exact rationals")


def contraction_check(Dv, trials=3):
    R = range(Dv)
    eta = [Fr(-1) if m == 0 else Fr(1) for m in R]               # diagonal metric, eta^{mm} = eta_{mm}
    u = [Fr(1)] + [Fr(0)]*(Dv - 1)                                 # u_mu = delta^0_mu (lower index)
    eb = [[(eta[m] if m == n else Fr(0)) + u[m]*u[n] for n in R] for m in R]   # etabar_{mu nu}
    CA, CC = Fr(Dv - 1, Dv - 3), Fr(2*(Dv - 2), Dv - 3)
    TA, TB, TC = {}, {}, {}
    for m in R:
        for n in R:
            for r in R:
                for s in R:
                    TA[m, n, r, s] = eb[m][r]*eb[s][n] + eb[m][s]*eb[r][n] - Fr(2, Dv - 3)*eb[m][n]*eb[r][s]
                    TB[m, n, r, s] = -(u[m]*eb[n][r]*u[s] + u[m]*eb[n][s]*u[r]
                                       + u[n]*eb[m][r]*u[s] + u[n]*eb[m][s]*u[r])
                    TC[m, n, r, s] = (Fr(2, (Dv - 3)*(Dv - 2)) * ((Dv - 3)*u[m]*u[n] + eb[m][n])
                                      * ((Dv - 3)*u[r]*u[s] + eb[r][s]))
    ok = True
    for _ in range(trials):
        P, Q, Pp, Qp = ([Fr(random.randint(-9, 9), random.randint(1, 5)) for _ in R] for _ in range(4))

        def Vup(Pv, Qv):                                           # V^{mu nu}, upper indices
            PQ = sum(eta[m]*Pv[m]*Qv[m] for m in R)
            Vl = [[Fr(1, 2)*(Pv[m]*Qv[n] + Pv[n]*Qv[m]) - (Fr(1, 2)*eta[m]*PQ if m == n else 0)
                   for n in R] for m in R]
            return [[eta[m]*eta[n]*Vl[m][n] for n in R] for m in R]

        V, Vp = Vup(P, Q), Vup(Pp, Qp)
        X = {lab: -sum(V[m][n]*Vp[r][s]*T[m, n, r, s] for m in R for n in R for r in R for s in R)
             for lab, T in (('A', TA), ('B', TB), ('C', TC))}

        def dot(A, B):                                             # spatial dot product
            return sum(A[i]*B[i] for i in range(1, Dv))

        b, c, d, e = dot(P, Pp), dot(Q, Qp), dot(P, Qp), dot(Q, Pp)
        al, alp = dot(P, Q), dot(Pp, Qp)
        pi_, pip = P[0]*Q[0], Pp[0]*Qp[0]
        termsA = -b*c + CA*pi_*pip - al*pip - pi_*alp              # printed (62), terms 1-4
        cross = -(d*e - al*alp)                                    # crossed spatial pair
        termsB = P[0]*Pp[0]*c + Pp[0]*Q[0]*d + P[0]*Qp[0]*e + Q[0]*Qp[0]*b   # terms 5-8
        termsC = -CC*pi_*pip                                       # term 9
        ok = ok and X['A'] == termsA + cross and X['B'] == termsB and X['C'] == termsC
        Qh = [Qp[0]] + [-Q[i] for i in range(1, Dv)]               # inner homogeneity: Q'_i -> -Q_i
        ok = ok and (dot(P, Qh)*e - al*dot(Pp, Qh)) == 0
        ok = ok and X['A'] != -(termsA + cross)                    # not KW07's printed sign pattern
    return ok


for Dv in (4, 5, 6):
    print(f"  D = {Dv}: -V V' T^I == printed (62) terms (+ crossed pair, which vanishes by homogeneity):",
          contraction_check(Dv))

# ---------------------------------------------------------------------------------------------
banner("(b) complete delta content of terms 2, 8, 9 (constant coincident values), momentum space")
p0, s = sp.symbols('p0 s')                 # s = |p|^2
psq = -p0**2 + s


def split_local(num):
    """num(p0,s) * (-i/p^2) = local polynomial + (-i r(s)/p^2); returns (local polynomial, r)."""
    q, r = sp.div(sp.Poly(num, p0), sp.Poly(psq, p0))
    assert sp.Poly(r, p0).degree() <= 0
    return sp.expand(-I*q.as_expr()), sp.expand(r.as_expr())


def to_ops(poly):
    """polynomial in p0^2, s (no constant) -> coefficients of (d0^2 delta, lap delta): p0^2 <-> -d0^2, s <-> -lap"""
    P_ = sp.Poly(poly, p0, s)
    return {'d0^2': -P_.coeff_monomial(p0**2), 'lap': -P_.coeff_monomial(s)}


# term 2 / term 9: outer d0 d0' on [c d0 d0' iDcf] = c d0^4 iDcf (d0' = -d0 on functions of x-x') <-> p0^4
loc2, rem2 = split_local(p0**4)
ops2 = to_ops(loc2)
inner2 = {'d0^2': -I, 'lap': 0}            # d0 d0'[i delta] = -i d0^2 delta
print("  term 2 (per unit C_A kappa^2 A_c): local =", ops2, " remainder numerator =", rem2,
      " (only |p|^2: canonical nonlocal part lap^2 iDcf)")
print("    inner delta part == {d0^2: -i}; outer content == {lap: -i} :",
      ops2['d0^2'] == inner2['d0^2'] and sp.simplify(ops2['lap'] - (-I)) == 0)
# term 8: outer d_i d_i' (= -lap <-> s) on [c d0 d0' iDcf] (d0 d0' = -d0^2 <-> p0^2)
loc8, rem8 = split_local(s*p0**2)
ops8 = to_ops(loc8)
print("  term 8 (per unit kappa^2 B_c): local =", ops8, " == inner delta part {lap: -i} (no outer content):",
      ops8 == {'d0^2': 0, 'lap': -I})

# ---------------------------------------------------------------------------------------------
banner("(c) fresh canonical delta engine")
t, tp = sp.symbols('t tp', negative=True)       # conformal times eta, eta'
H = sp.Symbol('H', positive=True)
D = sp.Symbol('D')
a, ap = -1/(H*t), -1/(H*tp)


def simp(x):
    return sp.simplify(sp.powsimp(sp.expand(x), force=True))


class Kern:
    """sum g[(n,l)](t,tp) d0^n lap^l G  +  sum dl[(n,l)](t) d0^n lap^l delta^D(x-x');  G = i Delta_cf(x-x')."""

    def __init__(self, g=None, dl=None):
        self.g = dict(g or {})
        self.dl = dict(dl or {})

    @staticmethod
    def G():
        return Kern({(0, 0): sp.Integer(1)})

    @staticmethod
    def delta(coef=1):
        return Kern({}, {(0, 0): sp.sympify(coef)})

    def add_dl(self, key, val):
        """b(t,tp) d0^n lap^l delta = sum_k C(n,k) [d_tp^k b]_{tp=t} d0^(n-k) lap^l delta (exact, jointly)."""
        n, l = key
        for k in range(n + 1):
            ck = sp.diff(val, tp, k).subs(tp, t)
            self.dl[(n - k, l)] = self.dl.get((n - k, l), 0) + sp.binomial(n, k)*ck

    def reduced(self):
        out = Kern({}, self.dl)
        todo = list(self.g.items())
        while todo:
            (n, l), c = todo.pop()
            if n >= 2:                                   # d0^n G = d0^(n-2) (lap G - i delta)
                todo.append(((n - 2, l + 1), c))
                out.add_dl((n - 2, l), -I*c)
            else:
                out.g[(n, l)] = out.g.get((n, l), 0) + c
        return out

    def d0(self):
        out = Kern()
        for (n, l), c in self.g.items():
            out.g[(n, l)] = out.g.get((n, l), 0) + sp.diff(c, t)
            out.g[(n + 1, l)] = out.g.get((n + 1, l), 0) + c
        for (n, l), b in self.dl.items():
            out.dl[(n, l)] = out.dl.get((n, l), 0) + sp.diff(b, t)
            out.dl[(n + 1, l)] = out.dl.get((n + 1, l), 0) + b
        return out.reduced()

    def d0p(self):
        out = Kern()
        for (n, l), c in self.g.items():
            out.g[(n, l)] = out.g.get((n, l), 0) + sp.diff(c, tp)
            out.g[(n + 1, l)] = out.g.get((n + 1, l), 0) - c       # G depends on eta - eta'
        for (n, l), b in self.dl.items():                          # b = b(t): only delta(eta - eta') varies
            out.dl[(n + 1, l)] = out.dl.get((n + 1, l), 0) - b
        return out.reduced()

    def lap(self, sgn=1):
        return Kern({(n, l + 1): sgn*c for (n, l), c in self.g.items()},
                    {(n, l + 1): sgn*b for (n, l), b in self.dl.items()})

    def mul(self, f):
        out = Kern({k: f*c for k, c in self.g.items()})
        for k, b in self.dl.items():
            out.add_dl(k, f*b)
        return out

    def scale(self, c):
        return Kern({k: c*v for k, v in self.g.items()}, {k: c*v for k, v in self.dl.items()})

    def __add__(self, o):
        r = Kern(self.g, self.dl)
        for k, v in o.g.items():
            r.g[k] = r.g.get(k, 0) + v
        for k, v in o.dl.items():
            r.dl[k] = r.dl.get(k, 0) + v
        return r

    def dpart(self):
        return Kern({}, self.dl)

    def gpart(self):
        return Kern(self.g, {})

    def clean(self):
        return Kern({k: simp(v) for k, v in self.g.items() if simp(v) != 0},
                    {k: simp(v) for k, v in self.dl.items() if simp(v) != 0})


def ds_basis(kern):
    """delta part -> coefficients of {a^2 Box, H a d0, lap, H^2 a^2} delta, with B (55):
       d0^2 delta = -a^2 Box delta - (D-2) H a d0 delta + lap delta."""
    dl = kern.clean().dl
    assert set(dl) <= {(2, 0), (1, 0), (0, 0), (0, 1)}, set(dl)
    b2, b1, b0, bl = (dl.get(k, 0) for k in ((2, 0), (1, 0), (0, 0), (0, 1)))
    return {'a2Box': simp(-b2), 'Had0': simp(b1/(H*a) - (D - 2)*b2), 'lap': simp(bl + b2),
            'H2a2': simp(b0/(H**2*a**2))}


Ac, Bc, Cc, k = sp.symbols('A_c B_c C_c k')
CA, CC = (D - 1)/(D - 3), 2*(D - 2)/(D - 3)
Gk = Kern.G()
inner00 = Gk.d0p().d0()                                   # d0 d0' iDcf
print("  d0 d0' iDcf == i delta - lap iDcf :",
      inner00.clean().dl == {(0, 0): I} and inner00.clean().g == {(0, 1): -1})
ID = inner00.dpart()                                       # the inner delta, i delta^D
loc2 = ds_basis(ID.mul(Ac).d0p().d0().scale(CA))
loc8 = ds_basis(ID.mul(Bc).lap(-1))
loc9 = ds_basis(ID.mul(Cc).d0p().d0().scale(-CC))
exp2 = {'a2Box': I*CA*Ac, 'Had0': I*CA*Ac*(D - 2), 'lap': -I*CA*Ac, 'H2a2': 0}
exp8 = {'a2Box': 0, 'Had0': 0, 'lap': -I*Bc, 'H2a2': 0}
exp9 = {'a2Box': -I*CC*Cc, 'Had0': -I*CC*Cc*(D - 2), 'lap': I*CC*Cc, 'H2a2': 0}


def same(d1, d2):
    return all(simp(sp.sympify(d1[kx]) - sp.sympify(d2[kx])) == 0 for kx in d2)


print("  (c1) inner-delta local parts == (64'), (65), (66') [per kappa^2, A_c, B_c, C_c kept symbolic]:",
      same(loc2, exp2), same(loc8, exp8), same(loc9, exp9))
# with the coincidence limits (49)-(51): A_c = -k Pc, B_c = -k/(D-2), C_c = k/((D-2)(D-3))
Pc = sp.Symbol('Pc')
sub = {Ac: -k*Pc, Bc: -k/(D - 2), Cc: k/((D - 2)*(D - 3))}
tot = {kx: sp.factor(simp((loc2[kx] + loc8[kx] + loc9[kx]).subs(sub))) for kx in loc2}
X = CA*Pc + 2/(D - 3)**2
exp67 = {'a2Box': -I*k*X, 'Had0': -I*k*X*(D - 2), 'lap': I*k*(X + 1/(D - 2)), 'H2a2': 0}
print("  (67') sum, per kappa^2:", tot)
print("       == i k {-X a^2Box - (D-2) X H a d0 + (X + 1/(D-2)) lap}, X = C_A Pc + 2/(D-3)^2 :",
      same(tot, exp67))

# (c2) the paper's groups 1, 2 of (64), second line (A_c constant), via i Delta_cf = (aa')^{D/2-1} F
F = Gk.mul((a*ap)**(1 - D/2))
grp1 = Gk.mul(a*ap).mul(Ac).d0p().d0().scale((D/2 - 1)**2*H**2)          # (aa')^{D/2} F = a a' iDcf
grp2_in = F.d0().mul(ap) + F.d0p().mul(a)                                 # (a' d0 + a d0') F
grp2 = grp2_in.mul((a*ap)**(D/2 - 1)).mul(Ac).d0p().d0().scale((D/2 - 1)*H)
grp3 = F.d0p().d0().mul((a*ap)**(D/2 - 1)).mul(Ac).d0p().d0()
full = inner00.mul(Ac).d0p().d0()
diff_ = (grp1 + grp2 + grp3 + full.scale(-1)).clean()
print("  (c2) group1 + group2 + group3 == full term 2 bracket (identity of (64), lines 2-3):",
      not diff_.g and not diff_.dl)
g12 = ds_basis(grp1.dpart() + grp2.dpart())
print("       outer-delta content of groups 1+2 :", g12)
print("       == -(D(D-2)/4) H^2 a^2 i A_c delta (no other structure) :",
      same(g12, {'a2Box': 0, 'Had0': 0, 'lap': 0, 'H2a2': -I*Ac*D*(D - 2)/4}))
pr64 = -(D - 2)*(3*D - 8)/4                                               # printed H^4 coefficient / (i A_c)
print("       printed (64) extra coefficient -(D-2)(3D-8)/4 equals it at D = 4:",
      simp((g12['H2a2']/(I*Ac) - pr64).subs(D, 4)) == 0,
      "; in general D: difference printed - content =", sp.factor(simp(pr64 - g12['H2a2']/(I*Ac))))
full_d = ds_basis(full.dpart())
print("       full term-2 bracket, all delta content (inner + outer):", full_d,
      " == i A_c {a^2 Box + (D-2) H a d0 - 2 lap} :",
      same(full_d, {'a2Box': I*Ac, 'Had0': I*Ac*(D - 2), 'lap': -2*I*Ac, 'H2a2': 0}))
# (c3) the printed +8 H^2 a^2 of (66): -C_C C_c x [groups 1+2 content] at D = 4, C_c = H^2/(4pi)^2 =: h
h = sp.Symbol('h')
v66 = simp((-CC*(g12['H2a2']/Ac)*h).subs(D, 4))
print("  (c3) -C_C C_c x (groups 1+2) at D = 4, per i H^2 a^2 (units i kappa^2 H^2/(4pi)^2):", v66,
      " == printed +8 :", simp(v66 - 8*I*h) == 0)

# ---------------------------------------------------------------------------------------------
banner("(d) delta x k ln(aa') piece of term 2 (inner delta only): two equivalent forms")
xs = sp.Symbol('x', real=True)
f = sp.Function('f')(t, xs)


class lna(sp.Function):
    """ln a(eta) = ln(-1/(H eta)) kept opaque, with d/d eta ln a = -1/eta = H a."""

    def fdiff(self, argindex=1):
        return -1/self.args[0]


L = lna(t)                                                 # ln a(eta); d0 L = H a
cs = k*(lna(t) + lna(tp))                                  # k ln(aa')


def act(kern, fun):
    """test-function action of the delta part: sum b(t) d0^n lap^l f  (lap -> d_x^2)."""
    out = 0
    for (n, l), b in kern.clean().dl.items():
        g = sp.diff(fun, t, n) if n else fun
        g = sp.diff(g, xs, 2*l) if l else g
        out += b*g
    return out


def boxa2(fun):                                            # a^2 Box f from B (55)
    return -sp.diff(fun, t, 2) - (D - 2)*H*a*sp.diff(fun, t) + sp.diff(fun, xs, 2)


def lapf(fun):
    return sp.diff(fun, xs, 2)


logpiece = ID.mul(cs).d0p().d0().scale(CA)                 # C_A d0 d0'[k ln(aa') i delta]
lhs = act(logpiece, f)
op_form = 2*I*CA*k*(L*(boxa2(f) + (D - 2)*H*a*sp.diff(f, t) - lapf(f)) - H*a*sp.diff(f, t))
O = lambda g: boxa2(g) + (D - 2)*H*a*sp.diff(g, t) - lapf(g)    # = -d0^2 g
sym_form = I*CA*k*(L*O(f) + O(L*f) + H**2*a**2*f)
print("  operator form 2 i C_A k {L[a^2Box + (D-2)Had0 - lap] - H a d0} :", simp(lhs - op_form) == 0)
print("  symmetric form i C_A k {ln(aa')[a^2Box + (D-2)Had0 - lap] + H^2 a^2} :", simp(lhs - sym_form) == 0)

# ---------------------------------------------------------------------------------------------
banner("(e) complete local content of the logarithm contributions (terms 1-4) + T13 4-point terms")
T1 = Gk.lap(-1).lap(-1).mul(cs).scale(-1)                  # -k^2 d_i d_i'[c d_j d_j' G] = -c lap^2 G
T2 = inner00.mul(cs).d0p().d0().scale(CA)                  # +C_A d0 d0'[c d0 d0' G]
T3 = Gk.d0p().lap(1).mul(cs).d0p().scale(-1)               # -d_i d0'[c d_i d0' G] = -d0'[c lap d0' G]
T4 = Gk.d0().lap(1).mul(cs).d0().scale(-1)                 # -d0 d_i'[c d0 d_i' G] = -d0[c lap d0 G]
for nm, T_ in (('term 1', T1), ('term 2', T2), ('term 3', T3), ('term 4', T4)):
    print(f"  {nm}: delta part action on f, per i k :", sp.factor(simp(act(T_, f)/(I*k))) if T_.clean().dl else 0)
logsum = T1 + T2 + T3 + T4
lhs_e = act(logsum, f)
d2op = lambda g: -sp.diff(g, t, 2) + lapf(g)               # flat d^2 = -d0^2 + lap
claim = I*k*(CA*(L*(d2op(f) - 2*lapf(f)) + (d2op(L*f) - 2*lapf(L*f)) + H**2*a**2*f)
             + 2*(L*lapf(f) + lapf(L*f)))
print("  complete local log content == i k {C_A[ln(aa')(d^2 - 2 lap) + H^2a^2] + 2 ln(aa') lap} :",
      simp(lhs_e - claim) == 0)
t13 = I*k*(-D*(D - 1)/4*(L*d2op(f) + d2op(L*f) + H**2*a**2*f) + D*(L*lapf(f) + lapf(L*f)))
tot_e = sp.expand(simp(lhs_e + t13))
derivs = sorted(tot_e.atoms(sp.Derivative), key=str)
Fs = sp.symbols('F0:%d' % (len(derivs) + 1))
rule = dict(zip(derivs, Fs[1:]))
rule[f] = Fs[0]
coeffs = sp.Poly(tot_e.xreplace(rule), *Fs).as_dict()
names = ['f'] + [str(dv).replace('Derivative', 'd') for dv in derivs]
print("  sum with T13's corrected finite 4-point terms, coefficient of each derivative of f:")
allD4 = True
for mon, cf in coeffs.items():
    j = list(mon).index(1)
    cfx = sp.factor(simp(cf))
    allD4 = allD4 and simp(cfx.subs(D, 4)) == 0
    print("     %-28s %s" % (names[j], cfx))
print("  every coefficient carries the factor (D-4), so the sum vanishes at D = 4 :", allD4)
rem = {kx: sp.factor(simp(v/k)) for kx, v in logsum.clean().g.items()}
print("  remainder (canonical nonlocal part) of the log contributions, per k, keys (n, l) = d0^n lap^l iDcf:", rem)
exp_rem = {(0, 2): (CA - 3)*(lna(t) + lna(tp)), (1, 1): (CA - 1)*H*(a - ap)}
print("  remainder == k{(C_A - 3) ln(aa') lap^2 + (C_A - 1) H (a - a') d0 lap} iDcf :",
      set(rem) == set(exp_rem) and all(simp(rem[kx] - exp_rem[kx]) == 0 for kx in exp_rem),
      "; at D = 4: C_A - 3 =", (CA - 3).subs(D, 4), ", C_A - 1 =", (CA - 1).subs(D, 4))

# ---------------------------------------------------------------------------------------------
banner("(f) T10 row test and d_j shares (units k/H^2), Laurent parts, combination with T13")
eps = sp.Symbol('eps')


def laurent(x):
    ex = sp.sympify(x).subs(Pc, 2/eps - sp.pi**2*eps/6).subs(D, 4 + eps)
    ser = sp.series(sp.simplify(ex), eps, 0, 1).removeO()
    return (sp.simplify(sp.expand(ser).coeff(eps, -1)), sp.simplify(sp.expand(ser).coeff(eps, 0)))


d14 = {'d1': 0, 'd2': -X, 'd3': 0, 'd4': X + 1/(D - 2), 'd5': 0, 'd6': -(D - 2)*X}
# consistency with (c): -i M^2 = i kappa^2 (k/H^2) sum d_j S_j  <->  tot = i k {d2 a^2Box + d6 Had0 + d4 lap + d3 H^2a^2}
print("  shares agree with (c) :", same({'a2Box': I*k*d14['d2'], 'Had0': I*k*d14['d6'], 'lap': I*k*d14['d4'],
                                          'H2a2': I*k*d14['d3']}, tot))
row = (sp.simplify(d14['d5'] - 2*(D - 2)*d14['d1']), sp.simplify(d14['d6'] - (D - 2)*(d14['d2'] - (D - 2)*d14['d1'])))
print("  T10 row test (d5 - 2(D-2) d1, d6 - (D-2)[d2 - (D-2) d1]) =", row, " passes exactly in D:", row == (0, 0))
print("  T14 shares, Laurent (1/eps residue, finite):", {kx: laurent(v) for kx, v in d14.items()})
prd = {'d2': -(Pc*CA + 2), 'd6': -(Pc*CA*(D - 2) + 4), 'd3': Pc*CA*(D - 2)*(3*D - 8)/4 + 4,
       'd4': Pc*CA + sp.Rational(5, 2)}                     # printed (67), a^{D/2} -> a^2
print("  printed (67): d6 - (D-2) d2 =", sp.factor(prd['d6'] - (D - 2)*prd['d2']), "(O(D-4): passes at the order printed);",
      " printed - derived d3 (Laurent):", laurent(prd['d3'] - d14['d3']))
d13 = {'d1': 0, 'd2': D*(D - 1)/4*Pc - D*(D - 4)/(2*(D - 2)*(D - 3)), 'd3': -D*(D - 1)/4,
       'd4': -D*Pc + (D - 1)*(D - 4)/((D - 2)*(D - 3)), 'd5': 0}
d13['d6'] = (D - 2)*d13['d2']
sums = {kx: laurent(d13[kx] + d14[kx]) for kx in ('d2', 'd3', 'd4', 'd6')}
print("  kinetic local shares, 4-point (T13) + 3-point (T14), Laurent:", sums)
print("  Pc coefficient of d2(T13) + d2(T14) =", sp.factor((d13['d2'] + d14['d2']).diff(Pc)),
      " (vanishes at D = 4, so the d2 and d6 poles cancel)")
