"""check_04_local_engine.py -- exact delta-function bookkeeping for the local parts of Paper B (62), (64)-(67).

Purpose
    Independent code check (T14 chapter, Secs. "Local parts" and "Which delta terms are genuine") of
    (64')-(67') and of the origin of the extra H^4 a^2 terms of the printed (64) and (66).  It does not
    replace the derivation.

Method (exact distribution algebra in the rescaled, flat frame; general D)
    A distribution in x (x' fixed) is stored as
        sum_{n,m} A_{n m}(eta,eta') lap^m d_eta^n G  +  sum_{j,m} b_{j m}(eta) lap^m d_eta^j delta^D(x-x'),
    with G = i Delta_cf(x;x') (a function of eta-eta' and x-x'), lap = nabla^2 (commutes with everything,
    since no coefficient depends on the spatial coordinates; d_i d'_i -> -lap).  Rules:
      * d_eta, d_eta' by the product rule; d_eta' G-derivatives = -d_eta (G depends on eta - eta');
        d_eta' [b(eta) d^j delta(eta-eta')] = -b d^{j+1} delta;
      * reduction  d_eta^2 G = lap G - i delta^D   [from d^2 i Delta_cf = i delta^D with the delta entirely in the
        time direction for the Feynman prescription; check_03 (a), (b)];
      * canonical form of delta terms: c(eta,eta') d^j delta(eta-eta') = sum_k binom(j,k) [d_eta'^k c]_{eta'=eta} d^{j-k} delta;
      * coefficient functions a = -1/(H eta), a' = -1/(H eta'), symbolic D in the exponents.
    The delta part is unique in this representation (G-terms carry at most one time derivative).
    Converted to the de Sitter basis with Box of (55): d_0^2 delta = -a^2 Box delta - (D-2) H a d_0 delta + lap delta.

What is checked
    (a) engine self-tests: d^2 G = i delta^D; a(eta') d_0 delta = a d_0 delta + H a^2 delta; c(eta,eta') delta = c(eta,eta) delta.
    (b) inner-delta local parts of terms 2, 8, 9 of (62) with constant coincident propagators
        A_c = k Pihat (Pihat = -Pc), B_c, C_c, and the delta x k ln(aa') piece of term 2: equal to derived.assemble().
    (c) the paper's split (64), second line, of d_0 d'_0 i Delta_cf = d_0 d'_0[(aa')^{D/2-1} F] into three groups:
        group 1 + group 2 + group 3 = full term (identity); the full delta content of groups 1 and 2, and of
        group 3 (inner and outer parts separately).  Result: groups 1+2 give -(D(D-2)/4) H^2 a^2 A_c i delta,
        the outer part of group 3 gives +(D(D-2)/4) H^2 a^2 A_c i delta - A_c i lap delta, so the total outer
        delta content of term 2 is the pure lap term -C_A A_c i lap delta (no H^2 a^2 term).
    (d) the printed (64) bracket at D = 4 equals [inner delta + full delta content of groups 1 and 2], i.e. the
        printed extra term -2 H^2 a^2 (D = 4) is the outer delta content of groups 1, 2 alone; in general D the
        printed coefficient -(D-2)(3D-8)/4 differs from that content -D(D-2)/4 by (D-2)(D-4)/2.
        The same mechanism reproduces the +8 H^2 a^2 of the printed (66) at D = 4.
    (e) hidden (outer) delta content of the normal parts of terms 2, 8, 9 with constant coincident propagators
        (hand-off to the normal-part tasks): -C_A A_c i lap delta, 0, +C_C C_c i lap delta.
    (f) hand-off to the logarithm task (T15): the delta x k ln(aa') piece of term 2 at D = 4, inner delta only
        and with the outer delta content of groups 1, 2 added; the local term printed in (69) is reproduced
        exactly by [inner delta with ln(aa') NOT differentiated by the outer derivatives] + [groups 1, 2].

Expected result
    all checks print True, except: the general-D comparison in (d) (marked 'expected False') and, in (f), the
    two comparisons of the printed (69) with 'inner + groups 1,2' and with 'inner only' (both False; the
    printed (69) matches the 'ln(aa') not differentiated' reading, printed True).

Runtime
    about 5 s.
"""
import sympy as sp
from derived import assemble

I = sp.I
D = sp.Symbol('D')
H = sp.Symbol('H', positive=True)
t, tp = sp.symbols('t tp', negative=True)          # eta, eta'
a, ap = -1/(H*t), -1/(H*tp)
Ac, Bc, Cc, kk = sp.symbols('A_c B_c C_c k')       # coincident constants; k of (45)
CA, CC = (D - 1)/(D - 3), 2*(D - 2)/(D - 3)


def simp(x):
    return sp.simplify(sp.powsimp(sp.expand(x), force=True))


class Dist:
    def __init__(self, g=None, dl=None):
        self.g = dict(g or {})      # (n, m) -> A(t, tp)
        self.dl = dict(dl or {})    # (j, m) -> b(t)

    @staticmethod
    def G():
        return Dist({(0, 0): sp.Integer(1)})

    def copy(self):
        return Dist(self.g, self.dl)

    def __add__(self, o):
        r = self.copy()
        for kx, v in o.g.items():
            r.g[kx] = r.g.get(kx, 0) + v
        for kx, v in o.dl.items():
            r.dl[kx] = r.dl.get(kx, 0) + v
        return r

    def scale(self, cst):            # multiply by a constant
        return Dist({kx: cst*v for kx, v in self.g.items()}, {kx: cst*v for kx, v in self.dl.items()})

    @staticmethod
    def canon_delta(cfun, j, m):
        """c(t,tp) d^j delta  ->  {(j-kx, m): binom(j,kx) [d_tp^kx c]_{tp=t}}"""
        out = {}
        for kx in range(j + 1):
            ck = sp.diff(cfun, tp, kx).subs(tp, t)
            out[(j - kx, m)] = out.get((j - kx, m), 0) + sp.binomial(j, kx)*ck
        return out

    def mul(self, cfun):             # multiply by a smooth function c(t, tp)
        r = Dist({kx: cfun*v for kx, v in self.g.items()})
        for (j, m), b in self.dl.items():
            for kx2, v in Dist.canon_delta(cfun, j, m).items():
                r.dl[kx2] = r.dl.get(kx2, 0) + b*v
        return r

    def reduce(self):
        r = Dist({}, self.dl)
        todo = list(self.g.items())
        while todo:
            (n, m), A = todo.pop()
            if n >= 2:               # d^n G = lap d^{n-2} G - i d^{n-2} delta
                todo.append(((n - 2, m + 1), A))
                for kx2, v in Dist.canon_delta(-I*A, n - 2, m).items():
                    r.dl[kx2] = r.dl.get(kx2, 0) + v
            else:
                r.g[(n, m)] = r.g.get((n, m), 0) + A
        return r

    def d0(self):                    # d_eta acting on everything
        r = Dist()
        for (n, m), A in self.g.items():
            r.g[(n, m)] = r.g.get((n, m), 0) + sp.diff(A, t)
            r.g[(n + 1, m)] = r.g.get((n + 1, m), 0) + A
        for (j, m), b in self.dl.items():
            r.dl[(j, m)] = r.dl.get((j, m), 0) + sp.diff(b, t)
            r.dl[(j + 1, m)] = r.dl.get((j + 1, m), 0) + b
        return r.reduce()

    def d0p(self):                   # d_eta' acting on everything
        r = Dist()
        for (n, m), A in self.g.items():
            r.g[(n, m)] = r.g.get((n, m), 0) + sp.diff(A, tp)
            r.g[(n + 1, m)] = r.g.get((n + 1, m), 0) - A
        for (j, m), b in self.dl.items():
            r.dl[(j + 1, m)] = r.dl.get((j + 1, m), 0) - b
        return r.reduce()

    def lapl(self, sign=1):          # multiply by sign*lap (d_i d'_i = -lap)
        return Dist({(n, m + 1): sign*v for (n, m), v in self.g.items()},
                    {(j, m + 1): sign*v for (j, m), v in self.dl.items()})

    def delta_part(self):
        return Dist({}, self.dl)

    def reg_part(self):
        return Dist(self.g, {})

    def clean(self):
        return Dist({kx: simp(v) for kx, v in self.g.items() if simp(v) != 0},
                    {kx: simp(v) for kx, v in self.dl.items() if simp(v) != 0})

    def is_zero(self):
        c = self.clean()
        return not c.g and not c.dl


def dS_basis(dist):
    """delta part -> coefficients of {a^2 Box, H a d_0, lap, H^2 a^2} delta (functions of t; Box from (55))."""
    dl = dist.clean().dl
    allowed = {(2, 0), (1, 0), (0, 0), (0, 1)}
    assert set(dl) <= allowed, f"unexpected delta structures {set(dl) - allowed}"
    b2, b1, b0, bl = (dl.get(kx, 0) for kx in ((2, 0), (1, 0), (0, 0), (0, 1)))
    # d^2 delta = -a^2 Box delta - (D-2) H a d delta + lap delta
    return {'a2Box': simp(-b2), 'Had0': simp(b1/(H*a) - (D - 2)*b2), 'lap': simp(bl + b2),
            'H2a2': simp(b0/(H**2*a**2))}


def sub_eq(d1, d2):
    return all(simp(d1[kx] - d2[kx]) == 0 for kx in d1)


print("== (a) engine self-tests ==")
G = Dist.G()
box_flat = G.d0().d0().scale(-1) + G.lapl()               # (-d_0^2 + lap) G
print("  d^2 G == i delta                       :", (box_flat + Dist({}, {(0, 0): -I})).is_zero())
lhs = Dist({}, {(1, 0): sp.Integer(1)}).mul(ap)           # a(eta') d_0 delta
rhs = Dist({}, {(1, 0): a, (0, 0): H*a**2})
print("  a' d_0 delta == a d_0 delta + H a^2 delta :", (lhs + rhs.scale(-1)).is_zero())
cf = sp.exp(t*tp)
print("  c(t,tp) delta == c(t,t) delta          :",
      (Dist({}, {(0, 0): 1}).mul(cf) + Dist({}, {(0, 0): -sp.exp(t*t)})).is_zero())

print("== (b) inner-delta local parts of terms 2, 8, 9 and the k ln(aa') piece of term 2 ==")
X = G.d0p().d0()                                          # d_0 d'_0 iDcf
Xd, Xr = X.delta_part(), X.reg_part()
print("  d_0 d'_0 iDcf = i delta - lap iDcf      :", (X + Dist({(0, 1): 1}, {(0, 0): -I})).is_zero())
loc2 = Xd.mul(Ac).d0p().d0().scale(CA)                    # C_A d_0 d'_0 [A_c (i delta)]
loc8 = Xd.mul(Bc).lapl(-1)                                # d_i d'_i [B_c (i delta)]
loc9 = Xd.mul(Cc).d0p().d0().scale(-CC)                   # -C_C d_0 d'_0 [C_c (i delta)]
class LNA(sp.Function):
    """ln a(eta) = ln(-1/(H eta)) as an opaque function with d/d eta LNA = -1/eta (= H a)."""
    def fdiff(self, argindex=1):
        return -1/self.args[0]


lnterm = kk*(LNA(t) + LNA(tp))                            # k ln(aa')
loc2log = Xd.mul(lnterm).d0p().d0().scale(CA)
B2, B8, B9, B2l = dS_basis(loc2), dS_basis(loc8), dS_basis(loc9), dS_basis(loc2log)
print("  term 2 :", B2)
print("  term 8 :", B8)
print("  term 9 :", B9)
lna = sp.Symbol('lna')
B2l = {kx: sp.factor(simp(v.subs(LNA(t), lna))) for kx, v in B2l.items()}
print("  term 2, k ln(aa') piece:", B2l)
# comparison with derived.assemble() (units -i kappa^2 k', k = H^2 k')
r = assemble()
Pc = sp.Symbol('Pc')
kp = sp.Symbol('kp')
subsA = {Ac: kk*(-Pc), Bc: kk*(-1/(D - 2)), Cc: kk/((D - 2)*(D - 3))}


def to_units(Bd):
    """kappa^2 x (dS basis) -> coefficients of {H2 Box, H3 d0, H2 lap, H4} in units -i kappa^2 k' (k = H^2 k').
       a^2 Box = (H^2 a^2 Box)/H^2 etc., so every coefficient is divided by -i k' H^2."""
    conv = {'a2Box': 'H2 Box', 'Had0': 'H3 d0', 'lap': 'H2 lap', 'H2a2': 'H4'}
    out = {}
    for kx, v in Bd.items():
        v2 = sp.expand(v.subs(subsA).subs(kk, H**2*kp))
        out[conv[kx]] = sp.simplify(v2/(-I*H**2*kp))
    return out


ok = True
for nm, Bd in (('B64', B2), ('B65', B8), ('B66', B9)):
    u = to_units(Bd)
    same = all(sp.simplify(u[kx] - r[nm][kx]) == 0 for kx in u)
    ok = ok and same
    print(f"  engine == derived.assemble() for ({nm[1:]}') :", same)
ul = {kx: sp.simplify(sp.expand(v.subs(kk, H**2*kp))/(-I*H**2*kp)) for kx, v in B2l.items()}
conv = {'a2Box': 'H2 Box', 'Had0': 'H3 d0', 'lap': 'H2 lap', 'H2a2': 'H4'}
print("  engine == derived.assemble() for the k ln(aa') piece of term 2 :",
      all(sp.simplify(sp.expand(ul[kx]) - r['term2_log'][conv[kx]]) == 0 for kx in ul))

print("== (c) the three groups of (64), second line (A_c constant) ==")
F = G.mul((a*ap)**(1 - D/2))                              # F = (aa')^{1-D/2} iDcf
grp1 = G.mul(Ac*a*ap).d0p().d0().scale((D/2 - 1)**2*H**2)            # (aa')^{D/2} F = a a' iDcf
inner2 = F.d0().mul(ap) + F.d0p().mul(a)                  # (a' d_0 + a d'_0) F
grp2 = inner2.mul(Ac*(a*ap)**(D/2 - 1)).d0p().d0().scale((D/2 - 1)*H)
Y = F.d0p().d0().mul((a*ap)**(D/2 - 1))                   # (aa')^{D/2-1} d_0 d'_0 F
grp3_inner = Y.delta_part().mul(Ac).d0p().d0()
grp3_outer = Y.reg_part().mul(Ac).d0p().d0()
full = X.mul(Ac).d0p().d0()                               # d_0 d'_0 [A_c d_0 d'_0 iDcf]
print("  group1 + group2 + group3 == full term (A_c const) :",
      (grp1 + grp2 + grp3_inner + grp3_outer + full.scale(-1)).is_zero())
print("  inner delta of group 3 == inner delta of the full term :",
      (grp3_inner + Xd.mul(Ac).d0p().d0().scale(-1)).is_zero())
g1, g2, g3o = dS_basis(grp1), dS_basis(grp2), dS_basis(grp3_outer)
print("  delta content, group 1        :", g1)
print("  delta content, group 2        :", g2)
print("  delta content, group 3 (outer):", g3o)
s12 = {kx: simp(g1[kx] + g2[kx]) for kx in g1}
tot_outer = {kx: simp(s12[kx] + g3o[kx]) for kx in g1}
print("  groups 1+2   == -(D(D-2)/4) H^2 a^2 A_c i delta        :",
      sub_eq(s12, {'a2Box': 0, 'Had0': 0, 'lap': 0, 'H2a2': -I*Ac*D*(D - 2)/4}))
print("  group 3 outer == +(D(D-2)/4) H^2 a^2 A_c i - A_c i lap   :",
      sub_eq(g3o, {'a2Box': 0, 'Had0': 0, 'lap': -I*Ac, 'H2a2': I*Ac*D*(D - 2)/4}))
print("  total outer delta content == -A_c i lap delta (no H^2 a^2) :",
      sub_eq(tot_outer, {'a2Box': 0, 'Had0': 0, 'lap': -I*Ac, 'H2a2': 0}))

print("== (d) origin of the extra H^4 a^2 terms of the printed (64), (66) ==")
inner = dS_basis(Xd.mul(Ac).d0p().d0())                  # = i A_c {a^2 Box + (D-2) H a d_0 - lap}
recon = {kx: simp(inner[kx] + s12[kx]) for kx in inner}  # inner + groups 1, 2
# printed (64) bracket, per unit i A_c:  {a^{D/2} Box + (D-2)[H a^{D/2-1} d0 - (3D-8)/4 H^2 a^{D/2}] - lap}
pr = {'a2Box': 1, 'Had0': D - 2, 'lap': -1, 'H2a2': -(D - 2)*(3*D - 8)/4}
rc = {kx: simp(recon[kx]/(I*Ac)) for kx in recon}
print("  [inner + groups 1,2] per i A_c :", rc)
print("  == printed (64) bracket at D = 4 (powers a^{D/2} -> a^2) :",
      all(simp((rc[kx] - pr[kx]).subs(D, 4)) == 0 for kx in rc))
print("  == printed (64) bracket in general D  (expected False)    :",
      all(simp(rc[kx] - pr[kx]) == 0 for kx in rc),
      "; H^2 a^2 coefficient: content", sp.factor(rc['H2a2']), " printed", sp.factor(pr['H2a2']),
      " difference", sp.factor(simp(pr['H2a2'] - rc['H2a2'])))
# (66): same mechanism with C_c = H^2/(4pi)^2 at D = 4 and -C_C = -4
h = sp.Symbol('h')                                       # h = H^2/(4 pi)^2
rc9 = {kx: simp(((recon[kx]/(I*Ac))*(-CC)*h).subs(D, 4)) for kx in recon}
print("  -C_C C(0) [inner + groups 1,2] at D=4, per i (H^2/(4pi)^2) :", rc9,
      "  == printed (66) {-4 a^2 Box, -8 H a d0, +4 lap, +8 H^2 a^2} :",
      rc9 == {'a2Box': -4*h, 'Had0': -8*h, 'lap': 4*h, 'H2a2': 8*h})

print("== (e) hidden (outer) delta content of the normal parts (hand-off) ==")
n2 = dS_basis(Xr.mul(Ac).d0p().d0().scale(CA))
n8 = dS_basis(Xr.mul(Bc).lapl(-1))
n9 = dS_basis(Xr.mul(Cc).d0p().d0().scale(-CC))
print("  term 2 normal part (A -> A_c):", n2, " == -C_A A_c i lap :",
      sub_eq(n2, {'a2Box': 0, 'Had0': 0, 'lap': -I*CA*Ac, 'H2a2': 0}))
print("  term 8 normal part (B -> B_c):", n8, " == 0 :", sub_eq(n8, {'a2Box': 0, 'Had0': 0, 'lap': 0, 'H2a2': 0}))
print("  term 9 normal part (C -> C_c):", n9, " == +C_C C_c i lap :",
      sub_eq(n9, {'a2Box': 0, 'Had0': 0, 'lap': I*CC*Cc, 'H2a2': 0}))

print("== (f) hand-off to T15: the same bookkeeping for the k ln(aa') part of term 2 (D = 4) ==")
cl = lnterm
g1l = G.mul(cl*a*ap).d0p().d0().scale((D/2 - 1)**2*H**2)
g2l = inner2.mul(cl*(a*ap)**(D/2 - 1)).d0p().d0().scale((D/2 - 1)*H)
innl = Xd.mul(cl).d0p().d0()


def basis_ln(dist):
    return {kx: sp.factor(simp(v.subs(LNA(t), lna))) for kx, v in dS_basis(dist).items()}


bi, b1l, b2l = basis_ln(innl), basis_ln(g1l), basis_ln(g2l)
s = {kx: sp.factor(simp((CA*(bi[kx] + b1l[kx] + b2l[kx])).subs(D, 4))) for kx in bi}
si = {kx: sp.factor(simp((CA*bi[kx]).subs(D, 4))) for kx in bi}
print("  inner delta only, C_A x [..] at D=4, per i k        :", {kx: sp.factor(v/(I*kk)) for kx, v in si.items()})
print("  inner + groups 1,2, C_A x [..] at D=4, per i k      :", {kx: sp.factor(v/(I*kk)) for kx, v in s.items()})
# printed (69), local part: i kappa^2 (H^2/8pi^2) ln(aa') {3 a^2 Box + 6 H a d0 - 6 H^2 a^2 - 3 lap}, ln(aa') -> 2 ln a
p69 = {'a2Box': 6*lna, 'Had0': 12*lna, 'lap': -6*lna, 'H2a2': -12*lna}
print("  printed (69) local part, per i k (ln(aa') = 2 ln a)  :", p69)
print("  printed (69) == inner + groups 1,2 :", all(sp.simplify(s[kx]/(I*kk) - p69[kx]) == 0 for kx in s),
      "   printed (69) == inner only :", all(sp.simplify(si[kx]/(I*kk) - p69[kx]) == 0 for kx in si))
# reading: ln(aa') -> 2 ln a pulled out of the outer derivatives (treated as constant) + groups 1, 2
inner_const = dS_basis(Xd.mul(Ac).d0p().d0())             # i A_c {a^2 Box + (D-2) H a d0 - lap}
pulled = {kx: sp.factor(simp((CA*inner_const[kx]/(I*Ac)*2*lna + CA*(b1l[kx] + b2l[kx])/(I*kk)).subs(D, 4)))
          for kx in inner_const}
print("  [ln(aa') not differentiated] + groups 1,2, per i k   :", pulled,
      "  == printed (69):", all(sp.simplify(pulled[kx] - p69[kx]) == 0 for kx in pulled))
