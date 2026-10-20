"""g11lib.py -- helper library for global test G11 (sign and normalization ledger).

Papers: A = arXiv:1409.7753v2, B = arXiv:1704.05880v3, C = arXiv:1708.01831v3 (= PRD 96, 105003 + Erratum
PRD 98, 029903(E)).  This file is new code written for G11; it shares no code with the T or G folders.

Contents
  1. Lg          exact logarithm placeholder: a sympy Function with d Lg(z) = dz/z that is never evaluated, so
                 every value is  r0 + r1 Lg(z1) + r2 Lg(z2) + ...  with exact rational r's.
  2. Engine4     independent D = 4 engine for the nonlocal one-loop kernel -iM~^2(x;x') (x != x') of the
                 rescaled field phi~ = a phi, from the definition A (13) = B (13):
                     -iM~^2_3pt = < i dS/dphi~(x) i dS/dphi~(x') >_0 ,   S = S_3 + S_K3
                 (the 4-point parts are proportional to delta^4(x-x') and do not contribute at x != x').
                 Cubic vertices of the linearized rescaled Lagrangian (textbook linearization, T01 (3)):
                     sqrt(-g~) g~^{mn} = eta^{mn} - kappa P^{mn},  P^{mn} = h^{mn} - eta^{mn} h/2,
                     sqrt(-g~) R~      = kappa R1,                 R1 = d_m d_n h^{mn} - d^2 h,
                     L_K3 = +(kappa/2) P^{mn} d_m phi~ d_n phi~   ->  dS_K3/dphi~ = -kappa d_m[P^{mn} d_n phi~],
                     L_3  = -(xi/2) kappa phi~^2 R1 = -kt phi~^2 R1  ->  dS_3/dphi~  = -2 kt phi~ R1,
                 with kt = kappa~ = (D-2) kappa/(8(D-1)) (= kappa/12 at D = 4).  Graviton propagator B (40),
                 (42)-(44) at D = 4; functions in units N = H^2/16pi^2 (B (45)-(48) at D = 4, B (58)):
                     iD_A = 4/y - 2 Lg(y) + 2 Lg(aa') + cA,   iD_B = iD_C = 4/y,   G = iD_cf = 4 aa'/y.
                 Derivatives: sympy differentiation in (eta, eta', u = x - x'), then exact substitution at a
                 rational point; d'_i = -d/du_i, d'_0 = d/d eta'.
  3. Literal printed formal expressions A (26), B (22), B (28) (with their printed prefactors) on the same
     machinery, so that "definition / printed" ratios can be read off.
  4. TableEval   evaluation of the nonlocal tables (external operator acting on f(x), x = y/4) at a point:
                 Box f = H^2[(4y - y^2) f'' + 4(2 - y) f'] (D = 4) and
                 Lap f = aa' H^2 [(4(y - 2) + 4u) f'' + 6 f'],  u = (a^2 + a'^2)/(aa');
                 scale factors and ln(aa') stand to the left (C conventions; T30-5, T31).
"""
import sympy as sp
from fractions import Fraction as Fr

ETA = (-1, 1, 1, 1)                       # diagonal Minkowski metric, mostly plus


class Lg(sp.Function):
    """ln(z) placeholder: derivative dz/z, never evaluated (keeps values exact)."""
    nargs = 1

    @classmethod
    def eval(cls, arg):
        return None

    def fdiff(self, argindex=1):
        return 1 / self.args[0]


eta, etap, u1, u2, u3 = sp.symbols('eta etap u1 u2 u3')
U = (u1, u2, u3)
cA = sp.Symbol('cA')


# --------------------------------------------------------------------------- tensors B (42)-(44) at general D
def tensors(D):
    """Lower-index tensor factors T^I_{mnrs} of B (42)-(44) as dicts {(m,n,r,s): coefficient}."""
    D = sp.Integer(D)
    d0 = (1, 0, 0, 0)
    eb = lambda m, n: (1 if m == n and m > 0 else 0)          # eta-bar_{mn}
    TA, TB, TC = {}, {}, {}
    for m in range(4):
        for n in range(4):
            for r in range(4):
                for s in range(4):
                    ta = eb(m, r) * eb(n, s) + eb(m, s) * eb(n, r) - sp.Rational(2) / (D - 3) * eb(m, n) * eb(r, s)
                    tb = -(d0[m] * d0[s] * eb(n, r) + d0[m] * d0[r] * eb(n, s)
                           + d0[n] * d0[s] * eb(m, r) + d0[n] * d0[r] * eb(m, s))
                    tc = (2 / ((D - 2) * (D - 3))) * ((D - 3) * d0[m] * d0[n] + eb(m, n)) \
                        * ((D - 3) * d0[r] * d0[s] + eb(r, s))
                    for T, v in ((TA, ta), (TB, tb), (TC, tc)):
                        v = sp.sympify(v)
                        if v != 0:
                            T[(m, n, r, s)] = v
    return {'A': TA, 'B': TB, 'C': TC}


def raise_all(T):
    return {k: v * ETA[k[0]] * ETA[k[1]] * ETA[k[2]] * ETA[k[3]] for k, v in T.items()}


def traces(Uu):
    """For an all-upper tensor U^{mnrs}: t1^{rs} = eta_{aa} U^{aars}, t2^{mn} = eta_{aa} U^{mnaa}, tt."""
    t1, t2, tt = {}, {}, sp.Integer(0)
    for (m, n, r, s), v in Uu.items():
        if m == n:
            t1[(r, s)] = t1.get((r, s), 0) + ETA[m] * v
        if r == s:
            t2[(m, n)] = t2.get((m, n), 0) + ETA[r] * v
        if m == n and r == s:
            tt += ETA[m] * ETA[r] * v
    return t1, t2, tt


def check_de_donder(D=4):
    """T^A + T^B + T^C = 2 eta_(m(r eta_s)n) - 2/(D-2) eta_mn eta_rs (flat de Donder tensor, A (134))."""
    T = tensors(D)
    bad = 0
    for m in range(4):
        for n in range(4):
            for r in range(4):
                for s in range(4):
                    e = lambda i, j: (ETA[i] if i == j else 0)
                    flat = e(m, r) * e(n, s) + e(m, s) * e(n, r) - sp.Rational(2, D - 2) * e(m, n) * e(r, s)
                    tot = sum(T[I].get((m, n, r, s), 0) for I in 'ABC')
                    if sp.simplify(tot - flat) != 0:
                        bad += 1
    return bad


# --------------------------------------------------------------------------- the D = 4 engine
class Engine4:
    """Direct D = 4 kernel at x != x' from the definition (13); see the module docstring."""

    def __init__(self, H, deform=None):
        self.H = exact(H)
        H = self.H
        a = -1 / (H * eta)
        ap = -1 / (H * etap)
        r2 = u1 ** 2 + u2 ** 2 + u3 ** 2
        y = sp.together(a * ap * H ** 2 * (r2 - (eta - etap) ** 2))
        self.y, self.a, self.ap = y, a, ap
        fA = 4 / y - 2 * Lg(y) + 2 * Lg(sp.together(a * ap)) + cA
        fB = 4 / y
        fC = 4 / y
        if deform == 'offshell':          # off-shell control: A -> A + y, C -> (101/100) C (breaks on-shell zeros)
            fA = fA + y
            fC = sp.Rational(101, 100) * fC
        self.f = {'A': fA, 'B': fB, 'C': fC, 'G': 4 * a * ap / y}
        self.T = tensors(4)
        self.Tu = {I: raise_all(self.T[I]) for I in 'ABC'}
        self.tr = {I: traces(self.Tu[I]) for I in 'ABC'}
        self._sym = {}
        self._val = {}
        self.pt = None

    # --- point handling
    def set_point(self, eta0, etap0, du):
        self.pt = {eta: exact(eta0), etap: exact(etap0),
                   u1: exact(du[0]), u2: exact(du[1]), u3: exact(du[2])}
        self._val = {}

    def point_data(self):
        p = self.pt
        a0 = (-1 / (self.H * p[eta]))
        ap0 = (-1 / (self.H * p[etap]))
        y0 = self.y.xreplace(p)
        return exact(a0), exact(ap0), exact(y0)

    # --- derivatives: counts (n0, m0, k1, k2, k3) with k_i = total d/du_i
    def _symd(self, name, key):
        if (name, key) in self._sym:
            return self._sym[(name, key)]
        n0, m0, k1, k2, k3 = key
        if key == (0, 0, 0, 0, 0):
            e = self.f[name]
        elif n0 > 0:
            e = sp.diff(self._symd(name, (n0 - 1, m0, k1, k2, k3)), eta)
        elif m0 > 0:
            e = sp.diff(self._symd(name, (n0, m0 - 1, k1, k2, k3)), etap)
        elif k1 > 0:
            e = sp.diff(self._symd(name, (n0, m0, k1 - 1, k2, k3)), u1)
        elif k2 > 0:
            e = sp.diff(self._symd(name, (n0, m0, k1, k2 - 1, k3)), u2)
        else:
            e = sp.diff(self._symd(name, (n0, m0, k1, k2, k3 - 1)), u3)
        self._sym[(name, key)] = e
        return e

    def dv(self, name, xs=(), xps=()):
        """Value of d_{xs} d'_{xps} f at the current point (xs, xps: lists of lower indices 0..3)."""
        cnt = [0] * 4
        cntp = [0] * 4
        for m in xs:
            cnt[m] += 1
        for m in xps:
            cntp[m] += 1
        key = (cnt[0], cntp[0], cnt[1] + cntp[1], cnt[2] + cntp[2], cnt[3] + cntp[3])
        sign = (-1) ** (cntp[1] + cntp[2] + cntp[3])
        if (name, key) not in self._val:
            self._val[(name, key)] = sp.expand(self._symd(name, key).xreplace(self.pt))
        return sign * self._val[(name, key)]

    def box(self, name, xs=(), xps=(), primed=False):
        """d^a d_a acting at x (primed=False) or x' (True), together with further derivatives xs, xps."""
        out = 0
        for al in range(4):
            if primed:
                out += ETA[al] * self.dv(name, xs, list(xps) + [al, al])
            else:
                out += ETA[al] * self.dv(name, list(xs) + [al, al], xps)
        return out

    # --- kernels (kappa = 1, kappa~ = kt), each in units N^2
    def K_CC(self, kt):
        """-4 kt^2 G <R1(x) R1(x')>, <R1 R1'> = sum_I U_I^{mnrs} Pi_mn(d) Pi_rs(d') iD_I."""
        S = 0
        for I in 'ABC':
            Uu = self.Tu[I]
            t1, t2, tt = self.tr[I]
            for (m, n, r, s), v in Uu.items():
                S += v * self.dv(I, [m, n], [r, s])
            for (m, n), v in t2.items():
                S -= v * self.box(I, [m, n], [], primed=True)
            for (r, s), v in t1.items():
                S -= v * self.box(I, [], [r, s], primed=False)
            # tt box box'
            bb = 0
            for al in range(4):
                for be in range(4):
                    bb += ETA[al] * ETA[be] * self.dv(I, [al, al], [be, be])
            S += tt * bb
        return sp.expand(-4 * kt ** 2 * self.dv('G') * S)

    def _P2U(self, I):
        """[P2 U]^{mnrs} = U^{mnrs} - (1/2) eta^{rs} t2^{mn}  (trace reversal on the x' pair)."""
        Uu = dict(self.Tu[I])
        t1, t2, tt = self.tr[I]
        out = dict(Uu)
        for (m, n), v in t2.items():
            for r in range(4):
                out[(m, n, r, r)] = out.get((m, n, r, r), 0) - sp.Rational(1, 2) * ETA[r] * v
        return {k: v for k, v in out.items() if v != 0}

    def _P1U(self, I):
        Uu = dict(self.Tu[I])
        t1, t2, tt = self.tr[I]
        out = dict(Uu)
        for (r, s), v in t1.items():
            for m in range(4):
                out[(m, m, r, s)] = out.get((m, m, r, s), 0) - sp.Rational(1, 2) * ETA[m] * v
        return {k: v for k, v in out.items() if v != 0}

    def _P1P2U(self, I):
        Uu = self.Tu[I]
        t1, t2, tt = self.tr[I]
        out = dict(Uu)
        for (r, s), v in t1.items():
            for m in range(4):
                out[(m, m, r, s)] = out.get((m, m, r, s), 0) - sp.Rational(1, 2) * ETA[m] * v
        for (m, n), v in t2.items():
            for r in range(4):
                out[(m, n, r, r)] = out.get((m, n, r, r), 0) - sp.Rational(1, 2) * ETA[r] * v
        for m in range(4):
            for r in range(4):
                out[(m, m, r, r)] = out.get((m, m, r, r), 0) + sp.Rational(1, 4) * ETA[m] * ETA[r] * tt
        return {k: v for k, v in out.items() if v != 0}

    def K_3K(self, kt):
        """(3K) = -2 kt d'_r { d'_s G <R1(x) P^{rs}(x')> },  <R1 P^{rs}'> = sum_I [P2 U_I]^{mnrs} Pi_mn(d) iD_I."""
        out = 0
        for I in 'ABC':
            W = self._P2U(I)
            # Pi_mn(d) = d_m d_n - eta_mn box
            for (m, n, r, s), v in W.items():
                X0 = self.dv(I, [m, n], [])
                X1 = self.dv(I, [m, n], [r])
                if m == n:
                    X0 -= ETA[m] * self.box(I, [], [], primed=False)
                    X1 -= ETA[m] * self.box(I, [], [r], primed=False)
                out += v * (X1 * self.dv('G', [], [s]) + X0 * self.dv('G', [], [r, s]))
        return sp.expand(-2 * kt * out)

    def K_K3(self, kt):
        """(K3) = -2 kt d_m { d_n G <P^{mn}(x) R1(x')> },  <P^{mn} R1'> = sum_I [P1 U_I]^{mnrs} Pi_rs(d') iD_I."""
        out = 0
        for I in 'ABC':
            W = self._P1U(I)
            for (m, n, r, s), v in W.items():
                X0 = self.dv(I, [], [r, s])
                X1 = self.dv(I, [m], [r, s])
                if r == s:
                    X0 -= ETA[r] * self.box(I, [], [], primed=True)
                    X1 -= ETA[r] * self.box(I, [m], [], primed=True)
                out += v * (X1 * self.dv('G', [n], []) + X0 * self.dv('G', [m, n], []))
        return sp.expand(-2 * kt * out)

    def K_KK(self):
        """i^2 kappa^2 d_m d'_r [ <P^{mn} P'^{rs}> d_n d'_s G ] = - sum_I [P1 P2 U_I]^{mnrs} d_m d'_r[iD_I d_n d'_s G]."""
        out = 0
        for I in 'ABC':
            W = self._P1P2U(I)
            for (m, n, r, s), v in W.items():
                term = (self.dv(I, [m], [r]) * self.dv('G', [n], [s])
                        + self.dv(I, [m], []) * self.dv('G', [n], [r, s])
                        + self.dv(I, [], [r]) * self.dv('G', [m, n], [s])
                        + self.dv(I) * self.dv('G', [m, n], [r, s]))
                out += v * term
        return sp.expand(-out)

    # --- literal printed formal expressions (printed prefactors included)
    def A26_printed(self, kt):
        """A (26) = B (20): -kt^2 iD_cf { d^2 d'^2 i[^a_a D^b_b] - [d_m d_n d'^2 + d'_m d'_n d^2] i[^a_a D^{mn}]
        + d_m d_n d'_a d'_b i[^{mn} D^{ab}] }  (printed index placement: trace on the x pair in both members)."""
        S = 0
        for I in 'ABC':
            Uu = self.Tu[I]
            t1, t2, tt = self.tr[I]
            bb = 0
            for al in range(4):
                for be in range(4):
                    bb += ETA[al] * ETA[be] * self.dv(I, [al, al], [be, be])
            S += tt * bb
            for (m, n), v in t1.items():            # i[^a_a D^{mn}] : trace on the x pair, free (mn)
                S -= v * (self.box(I, [m, n], [], primed=True) + self.box(I, [], [m, n], primed=False))
            for (m, n, r, s), v in Uu.items():
                S += v * self.dv(I, [m, n], [r, s])
        return sp.expand(-kt ** 2 * self.dv('G') * S)

    def B22_printed(self):
        """B (22): kappa^2 { 1/2 d_a d'^n[i[^{ab}D^r_r] d_b d'_n G] - d_a d'_r[i[^{ab}D^{rs}] d_b d'_s G]
        - 1/4 d^m d'^n[i[^a_a D^r_r] d_m d'_n G] + 1/2 d^m d'_r[i[^a_a D^{rs}] d_m d'_s G] }."""
        def dprod(I, c, i, ip, j, jp):          # d_i d'_ip [ iD_I d_j d'_jp G ]
            return c * (self.dv(I, [i], [ip]) * self.dv('G', [j], [jp]) + self.dv(I, [i], []) * self.dv('G', [j], [ip, jp])
                        + self.dv(I, [], [ip]) * self.dv('G', [i, j], [jp]) + self.dv(I) * self.dv('G', [i, j], [ip, jp]))
        out = 0
        for I in 'ABC':
            Uu = self.Tu[I]
            t1, t2, tt = self.tr[I]
            for (al, be), v in t2.items():          # i[^{ab} D^r_r]: trace on the x' pair
                for nu in range(4):
                    out += dprod(I, sp.Rational(1, 2) * v * ETA[nu], al, nu, be, nu)
            for (al, be, rh, si), v in Uu.items():
                out += dprod(I, -v, al, rh, be, si)
            for mu in range(4):
                for nu in range(4):
                    out += dprod(I, -sp.Rational(1, 4) * tt * ETA[mu] * ETA[nu], mu, nu, mu, nu)
            for (rh, si), v in t1.items():          # i[^a_a D^{rs}]: trace on the x pair
                for mu in range(4):
                    out += dprod(I, sp.Rational(1, 2) * v * ETA[mu], mu, rh, mu, si)
        return sp.expand(out)

    def B28_printed(self, kt):
        """B (28) with the printed coupling kt^2: 3K half (as printed: first slot contracted with x' derivatives)
        plus its mirror.  For the pair-symmetric T^I the slot reading does not matter (T18-4)."""
        out = 0
        for I in 'ABC':
            Uu = self.Tu[I]
            t1, t2, tt = self.tr[I]
            # 3K half: 2 d'_m[d'_n G d^2 i[^{mn}D^g_g]] - d'_m[d'^m G d^2 i[^a_a D^g_g]]
            #          - 2 d'_m[d'_n G d_r d_s i[^{mn}D^{rs}]] + d'_m[d'^m G d_r d_s i[^a_a D^{rs}]]
            # with first slot = x' pair: i[^{mn}D^g_g] -> trace over x pair = t1^{mn};
            # i[^{mn}D^{rs}] -> U^{rs mn}; i[^a_a D^{rs}] -> trace over x' pair = t2^{rs}.
            for (m, n), v in t1.items():
                out += 2 * v * (self.box(I, [], [m], primed=False) * self.dv('G', [], [n])
                                + self.box(I, [], [], primed=False) * self.dv('G', [], [m, n]))
            for m in range(4):
                out -= tt * ETA[m] * (self.box(I, [], [m], primed=False) * self.dv('G', [], [m])
                                      + self.box(I, [], [], primed=False) * self.dv('G', [], [m, m]))
            for (r, s, m, n), v in Uu.items():
                out -= 2 * v * (self.dv(I, [r, s], [m]) * self.dv('G', [], [n]) + self.dv(I, [r, s], []) * self.dv('G', [], [m, n]))
            for (r, s), v in t2.items():
                for m in range(4):
                    out += v * ETA[m] * (self.dv(I, [r, s], [m]) * self.dv('G', [], [m]) + self.dv(I, [r, s], []) * self.dv('G', [], [m, m]))
            # mirror (K3 half), x <-> x'
            for (m, n), v in t2.items():
                out += 2 * v * (self.box(I, [m], [], primed=True) * self.dv('G', [n], [])
                                + self.box(I, [], [], primed=True) * self.dv('G', [m, n], []))
            for m in range(4):
                out -= tt * ETA[m] * (self.box(I, [m], [], primed=True) * self.dv('G', [m], [])
                                      + self.box(I, [], [], primed=True) * self.dv('G', [m, m], []))
            for (m, n, r, s), v in Uu.items():
                out -= 2 * v * (self.dv(I, [m], [r, s]) * self.dv('G', [n], []) + self.dv(I, [], [r, s]) * self.dv('G', [m, n], []))
            for (r, s), v in t1.items():
                for m in range(4):
                    out += v * ETA[m] * (self.dv(I, [m], [r, s]) * self.dv('G', [m], []) + self.dv(I, [], [r, s]) * self.dv('G', [m, m], []))
        return sp.expand(kt ** 2 * out)


def log_split(expr):
    """Split an exact value into its rational part and the coefficients of the log placeholders, of the
    products of two placeholders and of cA:  returns (r0, {atom: coefficient}).  Raises if anything else remains."""
    expr = sp.expand(expr)
    atoms = sorted(expr.atoms(Lg), key=str)
    monos = list(atoms) + [cA]
    for i in range(len(atoms)):
        for j in range(i, len(atoms)):
            monos.append(atoms[i] * atoms[j])
    poly = sp.Poly(expr, *(list(atoms) + [cA]))
    coeffs = {}
    r0 = sp.Integer(0)
    for powers, c in poly.terms():
        if sum(powers) == 0:
            r0 += c
        else:
            mono = sp.Integer(1)
            for g, k in zip(list(atoms) + [cA], powers):
                mono *= g ** k
            coeffs[mono] = coeffs.get(mono, 0) + c
    for c in list(coeffs.values()) + [r0]:
        if not sp.sympify(c).is_Rational:
            raise ValueError('non-rational coefficient: %s' % c)
    return r0, coeffs


# --------------------------------------------------------------------------- closed forms (T24 (1), T26 (1))
def closed_KK(H, a, ap, y):
    """T24 (1): -iM~^2_kin / (kappa^2 N^2) = -H^4 [384 (aa')^3/y^3 + 1920 (aa')^2 (a-a')^2/y^4]."""
    p = a * ap
    return -H ** 4 * (384 * p ** 3 / y ** 3 + 1920 * p ** 2 * (a - ap) ** 2 / y ** 4)


def closed_X(H, a, ap, y):
    """T26 (1): -iM~^2_cross / (kappa kappa~ N^2) = -1536 H^4 (aa')^3 (y + 4)/y^4."""
    p = a * ap
    return -1536 * H ** 4 * p ** 3 * (y + 4) / y ** 4


# --------------------------------------------------------------------------- table evaluation
_ys = sp.Symbol('ys', positive=True)
_us = sp.Symbol('us')
PREF = {'aa3': (3, 0), 'aa2s': (2, 1), 'aa2': (2, 0), 'aa1s': (1, 1), 'aa1': (1, 0)}


class TableEval:
    """Evaluate a nonlocal table {(pref, nBox, nLap): {basis: coeff}} at a point (a, a', y0).

    basis keys: 'lam' = ln x/x, 'om' = 1/x, 'om2' = 1/x^2, 'lnx' = ln x (x = y/4); a prefix 'L_' multiplies by
    ln(aa').  The operator of a row is (aa')^p (a^2+a'^2)^q H^(4-2n-2m) Lap^m Box^n acting on f(x) only.
    Values are returned exactly as r0 + r1 Lg(y0/4) + r2 Lg(aa') + r3 Lg(y0/4) Lg(aa')."""

    def __init__(self, H):
        self.H = exact(H)
        xs = _ys / 4
        self.basis = {'lam': Lg(xs) / xs, 'om': 1 / xs, 'om2': 1 / xs ** 2, 'lnx': Lg(xs)}
        self._cache = {}

    def _box(self, g):
        H = self.H
        return sp.expand(H ** 2 * ((4 * _ys - _ys ** 2) * sp.diff(g, _ys, 2) + 4 * (2 - _ys) * sp.diff(g, _ys)))

    def _lap_red(self, g):
        """Lap without its prefactor aa'H^2: (4(y-2) + 4u) g'' + 6 g'."""
        return sp.expand((4 * (_ys - 2) + 4 * _us) * sp.diff(g, _ys, 2) + 6 * sp.diff(g, _ys))

    def op_function(self, b, n, m):
        key = (b, n, m)
        if key not in self._cache:
            g = self.basis[b]
            for _ in range(n):
                g = self._box(g)
            for _ in range(m):
                g = self._lap_red(g)
            self._cache[key] = g
        return self._cache[key]

    def row_value(self, key, b, a, ap, y0):
        pref, n, m = key
        p, q = PREF[pref]
        H = self.H
        L_aa = False
        if b.startswith('L_'):
            L_aa = True
            b = b[2:]
        g = self.op_function(b, n, m)
        u0 = (a ** 2 + ap ** 2) / (a * ap)
        val = g.xreplace({_ys: y0, _us: u0})
        val = (a * ap) ** p * (a ** 2 + ap ** 2) ** q * H ** (4 - 2 * n - 2 * m) * (a * ap * H ** 2) ** m * val
        if L_aa:
            val = val * Lg(a * ap)
        return sp.expand(val)

    def value(self, table, a, ap, y0, weight=1):
        out = 0
        for key, row in table.items():
            for b, c in row.items():
                out += exact(c) * self.row_value(key, b, a, ap, y0)
        return sp.expand(exact(weight) * out)


def exact(c):
    """Exact sympy Rational from int / Fraction / sympy number (never nsimplify: it can return radicals)."""
    if isinstance(c, Fr):
        return sp.Rational(c.numerator, c.denominator)
    c = sp.sympify(c)
    if not c.is_Rational:
        raise ValueError('not an exact rational: %s' % c)
    return c


def numeric(expr, a, ap, y0, prec=30):
    """Numerical value with the actual logarithms (spacelike points: y0 > 0)."""
    import mpmath as mp
    mp.mp.dps = prec
    e = expr.replace(Lg, lambda z: sp.log(z))
    return mp.mpf(sp.N(e, prec + 10))


def combine(*pairs):
    """Linear combination of tables: combine((T1, w1), (T2, w2), ...)."""
    out = {}
    for tab, w in pairs:
        for k, row in tab.items():
            r = out.setdefault(k, {})
            for b, v in row.items():
                r[b] = r.get(b, 0) + Fr(w) * Fr(v)
    return out
