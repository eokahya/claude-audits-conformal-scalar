"""g02lib.py -- shared machinery for global test G02 (Paper A, Table IV, pointwise at D = 4).

Paper A = S. Boran, E. O. Kahya, S. Park, arXiv:1409.7753v2 (pages quoted below are of that PDF).

Purpose
    G02 compares, at x != x' (spacelike) and D = 4,
      (a) the conformal-conformal 3-point self-mass evaluated directly,
          (a1) from the definition A (13) with the vertex A (22), normalization included, and
          (a2) from the printed A (26),
          with the actual D = 4 propagators A(y) + k ln(aa'), B(y), C(y), F(y) and naive derivatives;
      (b) the 13 operators of Table IV acting on their coefficient functions: as printed, and in the
          T12 variants (recomposed (114), corrected Totals, T08-1 logarithms).
    This module holds the machinery; the scripts check_G02_direct.py, check_G02_tableIV.py and
    check_engine.py use it.  Nothing is imported from other task folders.

Conventions (assumptions, stated in the notes)
    eta_{mu nu} = diag(-1, 1, 1, 1);  etabar = diag(0, 1, 1, 1) (A (32));  a = -1/(H eta), a' = -1/(H eta');
    y = aa'H^2 (|x - x'|^2 - (eta - eta')^2) (A (33)); x_T4 = y/4 is the paper's Table IV variable.
    H = 3/2 (not 1, so that wrong powers of H cannot hide).  Units: N = H^2/(16 pi^2) is set to 1 in the
    propagators, kappa_t = 1, and U = H^4/(4 pi)^4 = N^2 is the unit of Table IV, so every kernel below is
    in units kappa_t^2 U.

Part (a): class DirectKernel
    * The vertex operator is not typed by hand: sympy's euler_equations is applied to the printed Lagrangian
      A (22), L_3pt = -kappa_t phi^2 (-d_mu d^mu h + d_mu d_nu h^{mu nu}), with phi and the ten components
      h_{mu nu}(x) as independent fields; the coefficients of d_m d_n h_{ab} in delta S/delta phi are read off.
    * -iM^2_3pt = < i dS/dphi(x) i dS/dphi(x') >_0 (A (13)) = i^2 <phi phi'> sum c c' d d d' d' <h h'>, with
      <phi(x) phi(x')> = iDelta_cf = (aa')^{D/2-1} F(y) (A (27), (63)) and
      <h_{ab}(x) h_{cd}(x')> = sum_I [T^I]_{abcd} iDelta_I (A (42), (44)-(46)).
    * The printed (26): -kappa_t^2 iDelta_cf { d^2 d'^2 i[^a_a D^b_b] - [d_m d_n d'^2 + d'_m d'_n d^2] i[^a_a D^{mn}]
      + d_m d_n d'_a d'_b i[^{mn} D^{ab}] }, middle term with the printed placement (trace on the x pair in both
      members) or with the placement of (24)-(25) (ledger T04-3).
    * Derivatives: exact sympy differentiation in all eight coordinates (no d'_i = -d_i shortcut); values at
      rational points are exact rationals (every term carries two unprimed and two primed derivatives, so all
      logarithms are differentiated away).

Part (b): class FieldOps
    * x-derivatives in Cartesian conformal coordinates (eta, x1, x2, x3), x' fixed, exactly, in the field
      QQ(eta, x1, x2, x3).  A function is a pair (P, Q) meaning P ln(y/4) + Q, with d ln(y/4) = dy/y.
    * Box = -a^-2 d_eta^2 - 2 H a^-1 d_eta + a^-2 Lap (A (62) at D = 4), Lap = d1^2 + d2^2 + d3^2, applied literally.
    * Table IV (p. 16, read at 400 dpi), the printed Totals of Tables IX-XIX (pp. 22-27, read at 300 dpi),
      the corrected Totals (ledger T07-1 via T08, T08-1), the nonlocal parts of A (112)-(114) and of (A.114')
      (ledger T09-2), the row assembly and the direct route (Totals without localization).
"""
import itertools
import sympy as sp
from sympy import QQ
from sympy.polys.fields import field
import mpmath as mp

R = sp.Rational
H = R(3, 2)
mp.mp.dps = 50

# ----------------------------------------------------------------------------------------------- points
# Common x' (needed by FieldOps, which fixes x'); x varies.  a' = 6/5.
APRIME = R(6, 5)
XPRIME_SPACE = (R(1, 7), R(-2, 5), R(3, 11))
POINTS = {                         # name: (a, Delta x vector) ; x = x' + Delta x
    'P1': (R(2), (R(1, 2), R(-1, 3), R(2, 5))),
    'P2': (R(1), (R(1, 3), R(1, 5), R(-1, 4))),
    'P3': (R(1, 3), (R(2), R(-3, 2), R(5, 4))),
}
TIMELIKE = {'T1': (R(2), (R(1, 10), R(0), R(1, 20)))}     # used only in part (a), as an extra


def point_coords(name):
    """Exact coordinates (eta, x1, x2, x3, eta', x1', x2', x3') of a named point pair."""
    a, dx = POINTS[name] if name in POINTS else TIMELIKE[name]
    t = -1/(H*a)
    tp = -1/(H*APRIME)
    xs = tuple(XPRIME_SPACE[i] + dx[i] for i in range(3))
    return (t,) + xs + (tp,) + XPRIME_SPACE


def point_yu(name):
    """(a, a', y, u) at a named point; u = (a^2 + a'^2)/(aa')."""
    c = point_coords(name)
    a, ap = -1/(H*c[0]), -1/(H*c[4])
    S = sum((c[i] - c[4 + i])**2 for i in (1, 2, 3)) - (c[0] - c[4])**2
    return a, ap, a*ap*H**2*S, (a**2 + ap**2)/(a*ap)


def num(v, digits=30):
    """30-significant-digit string of an exact sympy number or an mpmath number."""
    if isinstance(v, (mp.mpf, mp.mpc)):
        return mp.nstr(v, digits)
    v = sp.sympify(v)
    if v.is_Rational:
        return mp.nstr(mp.mpf(v.p)/v.q, digits)
    return mp.nstr(mp.mpf(str(sp.N(v, 60))), digits)


def logval(P0, Q0, y0):
    """mp value of P0 ln(y0/4) + Q0 for exact rationals."""
    return mp.mpf(P0.p)/P0.q*mp.log(mp.mpf(y0.p)/y0.q/4) + mp.mpf(Q0.p)/Q0.q

# ============================================================================================== part (a)
D4 = 4
_u = [1, 0, 0, 0]
_etab = sp.diag(0, 1, 1, 1)
_eta = sp.diag(-1, 1, 1, 1)


def TA(m, n, r, s, D=D4):
    """[T^A]_{mn rs} = 2 etab_{m(r} etab_{s)n} - 2/(D-3) etab_{mn} etab_{rs}   (A (44))."""
    return (_etab[m, r]*_etab[s, n] + _etab[m, s]*_etab[r, n]) - R(2, D - 3)*_etab[m, n]*_etab[r, s]


def TB(m, n, r, s, D=D4):
    """[T^B]_{mn rs} = -4 delta^0_(m etab_n)(r delta^0_s)   (A (45)); (m n) and (r s) symmetrized."""
    return -(_u[m]*_etab[n, r]*_u[s] + _u[m]*_etab[n, s]*_u[r] + _u[n]*_etab[m, r]*_u[s] + _u[n]*_etab[m, s]*_u[r])


def TC(m, n, r, s, D=D4):
    """[T^C]_{mn rs} = 2/((D-3)(D-2)) [(D-3) d0_m d0_n + etab_mn][(D-3) d0_r d0_s + etab_rs]   (A (46))."""
    return R(2, (D - 3)*(D - 2))*((D - 3)*_u[m]*_u[n] + _etab[m, n])*((D - 3)*_u[r]*_u[s] + _etab[r, s])


def T_asym(m, n, r, s, D=D4):
    """A pair-NON-symmetric tensor d0_m d0_n etab_rs, used only as a control for the index placement (T04-3)."""
    return _u[m]*_u[n]*_etab[r, s]


def vertex_from_22():
    """Operator of delta S_3pt/delta phi from the printed A (22), by sympy's Euler-Lagrange routine.

    Returns (terms, check) with terms = [((a,b), (m,n), coef)], meaning
        delta S/delta phi(x) = phi(x) * sum coef * d_m d_n h_{ab}(x),   a <= b, m <= n,  kappa_t = 1,
    and check = the reconstruction residual (must be 0)."""
    from sympy.calculus.euler import euler_equations
    X = sp.symbols('t x1 x2 x3', real=True)
    phi = sp.Function('phi')(*X)
    hf = {(m, n): sp.Function('h%d%d' % (m, n))(*X) for m in range(4) for n in range(m, 4)}
    hl = lambda m, n: hf[(min(m, n), max(m, n))]
    d = lambda f, m: sp.diff(f, X[m])
    hup = lambda m, n: _eta[m, m]*_eta[n, n]*hl(m, n)              # h^{mn} = eta^{ma} eta^{nb} h_ab (diagonal eta)
    trace = sum(_eta[a, a]*hl(a, a) for a in range(4))             # h = h^mu_mu
    box_h = sum(_eta[m, m]*d(d(trace, m), m) for m in range(4))     # d_mu d^mu h
    ddh = sum(d(d(hup(m, n), m), n) for m in range(4) for n in range(4))
    kt = sp.Symbol('kappa_t')
    L3 = -kt*phi**2*(-box_h + ddh)                                  # A (22), verbatim
    eqs = euler_equations(L3, [phi] + list(hf.values()), X)
    e_phi = sp.expand(eqs[0].lhs)                                   # = dL/dphi (no derivatives of phi in (22))
    ex = sp.expand(e_phi/phi)
    terms = []
    recon = 0
    for (ab, f) in hf.items():
        for m in range(4):
            for n in range(m, 4):
                Dobj = sp.Derivative(f, X[m], X[n]) if m != n else sp.Derivative(f, (X[m], 2))
                c = ex.coeff(Dobj)
                if c != 0:
                    terms.append((ab, (m, n), sp.simplify(c.subs(kt, 1))))
                    recon += c*Dobj
    check = sp.simplify(ex - recon)
    return terms, check


class DirectKernel:
    """Exact pointwise evaluation of the 3-point kernel (part (a)) at D = 4."""

    def __init__(self):
        self.X = sp.symbols('t x1 x2 x3', real=True)
        self.XP = sp.symbols('tp xp1 xp2 xp3', real=True)
        self.a = -1/(H*self.X[0])
        self.ap = -1/(H*self.XP[0])
        S = sum((self.X[i] - self.XP[i])**2 for i in (1, 2, 3)) - (self.X[0] - self.XP[0])**2
        self.y = self.a*self.ap*H**2*S
        self._dexpr = {}
        self._dval = {}
        self.vertex, self.vertex_check = vertex_from_22()

    # --- propagator functions in units N = H^2/(16 pi^2); the D = 4 limits of A (48)-(50), (34)
    def functions(self, cA=0, klog=True, mult_A_log=1, mult_C=1, extra_A=0):
        y = self.y
        fA = 4/y - 2*mult_A_log*sp.log(y) + cA + extra_A
        if klog:
            fA += 2*sp.log(self.a*self.ap)                  # k ln(aa'), k = 2N at D = 4
        return {'A': fA, 'B': 4/y, 'C': mult_C*4/y}

    def subs_point(self, name):
        c = point_coords(name)
        return dict(zip(self.X + self.XP, c))

    def dval(self, fkey, fexpr, mn, rs, pname):
        """d_m d_n d'_r d'_s f at the point, exact (cached)."""
        k = (fkey, mn, rs)
        if k not in self._dexpr:
            g = fexpr
            for m in mn:
                g = sp.diff(g, self.X[m])
            for r in rs:
                g = sp.diff(g, self.XP[r])
            self._dexpr[k] = g
        kv = k + (pname,)
        if kv not in self._dval:
            v = sp.simplify(self._dexpr[k].xreplace(self.subs_point(pname)))
            if not v.is_Rational:
                raise ValueError('non-rational derivative value %s' % v)
            self._dval[kv] = v
        return self._dval[kv]

    def Gd(self, comps, ab, cd, mn, rs, pname):
        """d_mn d'_rs <h_ab(x) h_cd(x')> = sum_j T_j(ab cd) d d d' d' f_j."""
        tot = 0
        mn = tuple(sorted(mn))
        rs = tuple(sorted(rs))
        for (fkey, T, fexpr) in comps:
            c = T(ab[0], ab[1], cd[0], cd[1])
            if c != 0:
                tot += c*self.dval(fkey, fexpr, mn, rs, pname)
        return tot

    def iDcf(self, pname):
        """<phi(x) phi(x')> = aa' F(y), F = 4N/y (A (63) at D = 4), units N = 1."""
        a, ap, y0, u = point_yu(pname)
        return a*ap*4/y0

    def kernel_definition(self, comps, pname):
        """-iM^2_3pt from A (13) with the vertex of A (22): i * i * <phi phi'> * sum c c' d d d' d' <h h'>.
        Returns (kernel, list of the nonzero individual contributions to the double sum)."""
        contribs = []
        for (ab, mn, c1) in self.vertex:
            for (cd, rs, c2) in self.vertex:
                g = self.Gd(comps, ab, cd, mn, rs, pname)
                if g != 0:
                    contribs.append(c1*c2*g)
        br = sum(contribs)
        return (sp.I*sp.I)*self.iDcf(pname)*br, contribs

    def bracket26(self, comps, pname, placement='printed'):
        """The four terms of the bracket of A (26) (indices raised with eta).  Returns (bracket, [t1, t2a, t2b, t3])."""
        e = lambda m: _eta[m, m]
        rng = range(4)
        t1 = sum(e(al)*e(be)*e(m)*e(r)*self.Gd(comps, (al, al), (be, be), (m, m), (r, r), pname)
                 for al in rng for be in rng for m in rng for r in rng)
        if placement == 'printed':      # -d_m d_n d'^2 i[^a_a Delta^{mn}]: unprimed derivatives on the x' pair
            t2a = sum(e(al)*e(m)*e(n)*e(r)*self.Gd(comps, (al, al), (m, n), (m, n), (r, r), pname)
                      for al in rng for m in rng for n in rng for r in rng)
        else:                           # -d_m d_n d'^2 i[^{mn} Delta^b_b] (A (24)-(25); ledger T04-3)
            t2a = sum(e(m)*e(n)*e(be)*e(r)*self.Gd(comps, (m, n), (be, be), (m, n), (r, r), pname)
                      for be in rng for m in rng for n in rng for r in rng)
        t2b = sum(e(al)*e(m)*e(n)*e(s)*self.Gd(comps, (al, al), (m, n), (s, s), (m, n), pname)
                  for al in rng for m in rng for n in rng for s in rng)
        t3 = sum(e(m)*e(n)*e(p)*e(q)*self.Gd(comps, (m, n), (p, q), (m, n), (p, q), pname)
                 for m in rng for n in rng for p in rng for q in rng)
        return t1 - t2a - t2b + t3, [t1, -t2a, -t2b, t3]

    def kernel_26(self, comps, pname, placement='printed'):
        """-iM^2_3pt as printed in A (26): -kappa_t^2 iDelta_cf {bracket}, kappa_t = 1."""
        br, parts = self.bracket26(comps, pname, placement)
        return -self.iDcf(pname)*br, parts

    def comps_standard(self, **kw):
        f = self.functions(**kw)
        return [('A' + str(sorted(kw.items())), TA, f['A']),
                ('B' + str(sorted(kw.items())), TB, f['B']),
                ('C' + str(sorted(kw.items())), TC, f['C'])]


# ============================================================================================== part (b)
class FieldOps:
    """Exact x-derivatives of functions of (x, x') with x' fixed, in QQ(eta, x1, x2, x3).

    A function is a pair (P, Q) = P ln(y/4) + Q, P and Q in the field; d ln(y/4) = dy/y."""

    def __init__(self):
        self.K, self.t, self.x1, self.x2, self.x3 = field('t,x1,x2,x3', QQ)
        self.gens = (self.t, self.x1, self.x2, self.x3)
        h = QQ(int(H.p), int(H.q))
        self.h = h
        tp = -1/(H*APRIME)
        self.tp = QQ(int(tp.p), int(tp.q))
        xp = [QQ(int(v.p), int(v.q)) for v in XPRIME_SPACE]
        self.a = -1/(h*self.t)
        self.ap = -1/(h*self.tp)
        S = (self.x1 - xp[0])**2 + (self.x2 - xp[1])**2 + (self.x3 - xp[2])**2 - (self.t - self.tp)**2
        self.y = self.a*self.ap*h**2*S
        self.zero = self.K(0)
        self.base = {
            'lam': (4/self.y, self.zero),           # ln(x)/x with x = y/4
            'om': (self.zero, 4/self.y),            # 1/x
            'lnx': (self.K(1), self.zero),          # ln x  (= ln y - ln 4)
            'iy1': (self.zero, 1/self.y),
            'iy2': (self.zero, 1/self.y**2),
            'iy3': (self.zero, 1/self.y**3),
            'iy4': (self.zero, 1/self.y**4),
        }
        self._img = {}
        self.pref = {
            'p3': (self.a*self.ap)**3,
            'p2s': (self.a*self.ap)**2*(self.a**2 + self.ap**2),
            'p2': (self.a*self.ap)**2,
            'p1s': (self.a*self.ap)*(self.a**2 + self.ap**2),
            'p1': self.a*self.ap,
        }

    # pair calculus
    def d(self, pq, v):
        P, Q = pq
        return (P.diff(v), P*self.y.diff(v)/self.y + Q.diff(v))

    @staticmethod
    def add(*ps):
        P = ps[0][0]
        Q = ps[0][1]
        for p in ps[1:]:
            P = P + p[0]
            Q = Q + p[1]
        return (P, Q)

    @staticmethod
    def scal(c, p):
        return (c*p[0], c*p[1])

    def lap(self, pq):
        return self.add(*[self.d(self.d(pq, v), v) for v in (self.x1, self.x2, self.x3)])

    def box(self, pq):
        """A (62) at D = 4: -a^-2 d_eta^2 - 2 H a^-1 d_eta + a^-2 Lap, with a^-1 = -H eta."""
        h2 = self.h**2
        t = self.t
        dt = self.d(pq, t)
        dtt = self.d(dt, t)
        return self.add(self.scal(-h2*t**2, dtt), self.scal(2*h2*t, dt), self.scal(h2*t**2, self.lap(pq)))

    def image(self, g, nbox, nlap):
        """Box^nbox Lap^nlap applied to the basic function g (cached; Box first, then Lap)."""
        k = (g, nbox, nlap)
        if k not in self._img:
            if nlap > 0:
                self._img[k] = self.lap(self.image(g, nbox, nlap - 1))
            elif nbox > 0:
                self._img[k] = self.box(self.image(g, nbox - 1, 0))
            else:
                self._img[k] = self.base[g]
        return self._img[k]

    def at(self, f, pname):
        """Exact value of a field element at the named point (x' is the common one)."""
        c = point_coords(pname)
        vals = [QQ(int(v.p), int(v.q)) for v in c[:4]]
        nv = f.numer(*vals)
        dv = f.denom(*vals)
        q = nv/dv
        return sp.Rational(int(q.numerator), int(q.denominator))

    def pair_at(self, pq, pname):
        return self.at(pq[0], pname), self.at(pq[1], pname)


# ----------------------------------------------------------------------------- Table IV and the Totals
# Row keys (prefactor, n_Box, n_Lap); H power = 4 - 2 n_Box - 2 n_Lap.  Order as printed (rows R1..R13).
ROWS = [('R1', 'p3', 3, 0), ('R2', 'p3', 2, 0), ('R3', 'p3', 1, 0), ('R4', 'p3', 0, 0),
        ('R5', 'p2s', 3, 0), ('R6', 'p2s', 2, 0), ('R7', 'p2s', 1, 0), ('R8', 'p2s', 0, 0),
        ('R9', 'p2', 0, 1), ('R10', 'p2', 1, 1), ('R11', 'p1s', 0, 1), ('R12', 'p1s', 1, 1), ('R13', 'p1', 0, 2)]
ROW_OPERATOR_TEX = {'R1': "(aa')^3 Box^3/H^2", 'R2': "(aa')^3 Box^2", 'R3': "(aa')^3 H^2 Box", 'R4': "(aa')^3 H^4",
                    'R5': "(aa')^2 s Box^3/H^2", 'R6': "(aa')^2 s Box^2", 'R7': "(aa')^2 s H^2 Box",
                    'R8': "(aa')^2 s H^4", 'R9': "(aa')^2 H^2 Lap", 'R10': "(aa')^2 Lap Box",
                    'R11': "(aa') s H^2 Lap", 'R12': "(aa') s Lap Box", 'R13': "(aa') Lap^2"}

# Printed Table IV, p. 16 (read at 400 dpi in G02).  Coefficients of kappa_t^2 H^4/(4 pi)^4;
# lam = ln x/x, om = 1/x, x = y/4.
TABLE_IV_PRINTED = {
    'R1': {'lam': R(9, 5)},
    'R2': {'lam': R(9), 'om': R(-21, 5)},
    'R3': {'lam': R(-267, 5), 'om': R(51)},
    'R4': {'lam': R(258, 5), 'om': R(-549, 5)},
    'R5': {'lam': R(-9, 10)},
    'R6': {'lam': R(-99, 10), 'om': R(-9, 10)},
    'R7': {'lam': R(36), 'om': R(-51, 2)},
    'R8': {'lam': R(-108, 5), 'om': R(174, 5)},
    'R9': {'lam': R(128, 5), 'om': R(166, 5)},
    'R10': {'lam': R(-64, 5)},
    'R11': {'lam': R(-4), 'om': R(-2)},
    'R12': {'lam': R(2), 'om': R(2)},
    'R13': {},
}

# T12's corrected Table IV (booking V5), transcribed from the T12 result box (notes/chapters/T12.tex).
TABLE_IV_T12 = {
    'R1': {'lam': R(9, 5)},
    'R2': {'lam': R(9), 'om': R(-21, 5)},
    'R3': {'lam': R(-243, 5), 'om': R(243, 5)},
    'R4': {'lam': R(234, 5), 'om': R(-537, 5)},
    'R5': {'lam': R(-9, 10)},
    'R6': {'lam': R(-99, 10), 'om': R(-9, 10)},
    'R7': {'lam': R(162, 5), 'om': R(-237, 10)},
    'R8': {'lam': R(-18), 'om': R(33)},
    'R9': {'lam': R(-32, 5), 'om': R(-234, 5), 'lnx': R(72)},
    'R10': {'lam': R(16, 5)},
    'R11': {'lam': R(-4), 'om': R(-2)},
    'R12': {'lam': R(2), 'om': R(2)},
    'R13': {'lnx': R(-8)},
}

# (aa')^{D/2-1} X at D = 4 for the eleven operators A (80)-(90): lists of (prefactor, H power, n_Box, n_Lap, weight).
# gamma3 = 2 gamma1 + gamma2 and eps3 = 2 eps1 + eps2 are split (A (85), (89)).
OPS = {
    'alpha': [('p3', 0, 2, 0, 1)],
    'beta1': [('p3', 2, 1, 0, 1)],
    'beta2': [('p2s', 2, 1, 0, 1)],
    'gamma1': [('p3', 4, 0, 0, 1)],
    'gamma2': [('p2s', 4, 0, 0, 1)],
    'gamma3': [('p3', 4, 0, 0, 2), ('p2s', 4, 0, 0, 1)],
    'delta': [('p1s', 0, 1, 1, 1)],
    'eps1': [('p2', 2, 0, 1, 1)],
    'eps2': [('p1s', 2, 0, 1, 1)],
    'eps3': [('p2', 2, 0, 1, 2), ('p1s', 2, 0, 1, 1)],
    'zeta': [('p1', 0, 0, 2, 1)],
}
OPNAMES = list(OPS)

_D = sp.Symbol('D')
_K1 = sp.gamma(_D/2 - 1)**2           # the common H^{2D-4} pi^{-D} is the D = 4 unit H^4/pi^4
_K0 = sp.gamma(_D/2)**2

# Printed Totals (pp. 22-27, read at 300 dpi): [ (1/y)^D, (1/y)^(D-1), (1/y)^(D-2) ] exact in D (units
# H^{2D-4} pi^{-D}), and the D = 4 coefficient of 1/y (units H^4/pi^4).
TOTALS_PRINTED_EXACT = {
    'alpha': (0, 0, -(_D + 2)*(_D + 4)*_K1/(128*(_D - 2)*(_D + 1)), R(-3, 32)),
    'beta1': (0, 0, (_D - 1)*(_D + 2)*(_D + 4)*_K1/(128*(_D + 1)), R(9, 16)),
    'beta2': (0, 0, -(_D - 2)*(_D + 2)*(_D + 4)*_K1/(256*(_D + 1)), R(-3, 16)),
    'gamma1': ((_D - 20)*(_D - 2)*(_D - 1)*_D*(_D + 2)*_K1/(32*(_D + 1)),
               (_D - 2)*(_D**5 - 35*_D**4 + 72*_D**3 - 100*_D**2 - 320*_D + 256)*_K1/(256*(_D + 1)),
               (_D**7 - 51*_D**6 + 240*_D**5 + 532*_D**4 - 5008*_D**3 + 7072*_D**2 + 1472*_D - 5632)*_K0
               / (1024*(_D - 2)**2*(_D + 1)),
               R(-27, 16)),
    'gamma2': (3*(_D - 2)*_D*(_D**2 + _D - 2)*_K1/(8*(_D + 1)),
               (_D - 2)*(_D**4 + 18*_D**3 - 17*_D**2 + 8*_D + 8)*_K1/(64*(_D + 1)),
               -(_D**7 - 55*_D**6 + 536*_D**5 - 2424*_D**4 + 4916*_D**3 - 1840*_D**2 - 5552*_D + 4544)*_K1
               / (1024*(_D - 2)*(_D + 1)),
               R(3, 16)),
    'gamma3': (0, 0, 0, R(3, 16)),
    'delta': (0, 0, 0, R(1, 32)),
    'eps1': (0, 0, (_D**4 + 12*_D**3 - 24*_D**2 - 20*_D + 16)*_K1/(64*(_D**2 - 1)), R(27, 32)),
    'eps2': (0, 0, -(_D - 2)*(13*_D**2 + 6*_D - 16)*_K1/(128*(_D**2 - 1)), R(0)),
    'eps3': (0, 0, (_D + 2)*(_D + 4)*_K0/(32*(_D**2 - 1)), R(-1, 16)),
    'zeta': (0, 0, 0, R(0)),
}
# Ledger T07-1 (Total recomputed by T08): Table XVI (1/y)^{D-2} and 1/y coefficients.
EPS1_CORRECTED_EXACT = (0, 0, (_D**4 - 12*_D**3 + 4*_D**2 + 24*_D - 32)*_K1/(64*(_D**2 - 1)), R(-21, 32))
# Ledger T08-1: dropped D = 4 logarithms (units H^4/pi^4): f_eps1 > +9/32 ln y, f_zeta > -1/32 ln y.
LOGS_T08 = {'eps1': R(9, 32), 'zeta': R(-1, 32)}


def totals_D4(version='printed'):
    """D = 4 Totals in units U = H^4/(4 pi)^4: {X: [P0, P1, P2, I, c]} with
    f_X = P0/y^4 + P1/y^3 + P2/y^2 + I/y + c ln y.  version: 'printed', 'corrected_nolog', 'corrected'."""
    out = {}
    for X, (p0, p1, p2, i1) in TOTALS_PRINTED_EXACT.items():
        if X == 'eps1' and version != 'printed':
            p0, p1, p2, i1 = EPS1_CORRECTED_EXACT
        vals = [sp.simplify(sp.sympify(p).subs(_D, 4)) for p in (p0, p1, p2)] + [sp.sympify(i1)]
        c = LOGS_T08.get(X, 0) if version == 'corrected' else 0
        out[X] = [256*v for v in vals] + [256*sp.sympify(c)]
    return out


# Nonlocal parts at D = 4 of the localization identities, as {(n, g): coefficient} meaning coeff * (Box/H^2)^n g.
NL2 = {(1, 'lam'): R(-1, 16), (0, 'lam'): R(1, 8), (0, 'om'): R(-1, 16)}                       # A (112)
NL1 = {(2, 'lam'): R(-2, 256), (1, 'lam'): R(8, 256), (1, 'om'): R(-2, 256),
       (0, 'lam'): R(-8, 256), (0, 'om'): R(4, 256)}                                             # A (113)
NL0 = {
    # (A.114') = (1/24)(Box/H^2) NL1, i.e. A (106) applied to all of (113) (ledger T09-2)
    'A114p': {(3, 'lam'): R(-1, 12*256), (2, 'lam'): R(1, 3*256), (2, 'om'): R(-1, 12*256),
              (1, 'lam'): R(-1, 3*256), (1, 'om'): R(1, 6*256)},
    # the form that reproduces the printed Table IV (T12: T1 + T2 + T3, last group without Box/H^2)
    'used': {(3, 'lam'): R(-1, 12*256), (2, 'lam'): R(1, 3*256), (2, 'om'): R(-1, 12*256),
             (0, 'lam'): R(-1, 3*256), (0, 'om'): R(1, 6*256)},
    # A (114) as printed: -(1/4^D){ (1/12) B^3 L + B^2 [L/3 - R/12] - L/3 + R/6 }, L = lam, R = om
    'printed': {(3, 'lam'): R(-1, 12*256), (2, 'lam'): R(-1, 3*256), (2, 'om'): R(1, 12*256),
                (0, 'lam'): R(1, 3*256), (0, 'om'): R(-1, 6*256)},
}


def nonlocal_form(P, nl0):
    """Nonlocal representation of f = P0/y^4 + P1/y^3 + P2/y^2 + I/y + c ln y as {(n, g): coeff}."""
    P0, P1, P2, I1, c = P
    out = {}

    def acc(form, w):
        for k, v in form.items():
            out[k] = out.get(k, 0) + w*v
    acc(NL0[nl0], P0)
    acc(NL1, P1)
    acc(NL2, P2)
    acc({(0, 'om'): R(1, 4)}, I1)          # 1/y = (1/4)(1/x)
    acc({(0, 'lnx'): 1}, c)                # ln y = ln x + ln 4; the constant is annihilated (eps1, zeta carry Lap)
    return {k: v for k, v in out.items() if v != 0}


def assemble_rows(totals, nl0):
    """Table IV rows from the Totals: compose (aa')X with the nonlocal forms and sort into the 13 rows."""
    rows = {r[0]: {} for r in ROWS}
    key2row = {(p, nb, nl): name for (name, p, nb, nl) in ROWS}
    for X, P in totals.items():
        form = nonlocal_form(P, nl0)
        for (pref, hp, nb, nl, w) in OPS[X]:
            for (n, g), c in form.items():
                rk = (pref, nb + n, nl)
                hpow = hp - 2*n
                if rk not in key2row:
                    raise ValueError('term outside Table IV rows: %s' % (rk,))
                assert hpow == 4 - 2*(nb + n) - 2*nl
                name = key2row[rk]
                rows[name][g] = rows[name].get(g, 0) + w*c
    return {k: {g: v for g, v in d.items() if v != 0} for k, d in rows.items()}


def eval_rows(F, rows, pname):
    """Sum over rows of O_r[g_r] at a point, exact.  Returns (P, Q, per-row list of (P, Q))."""
    per = []
    for (name, pref, nb, nl) in ROWS:
        P = sp.Integer(0)
        Q = sp.Integer(0)
        if rows.get(name):
            pv = F.at(F.pref[pref], pname)*H**(4 - 2*nb - 2*nl)
            for g, c in rows[name].items():
                p0, q0 = F.pair_at(F.image(g, nb, nl), pname)
                P += pv*c*p0
                Q += pv*c*q0
        per.append((name, P, Q))
    return sum(p[1] for p in per), sum(p[2] for p in per), per


def eval_direct(F, totals, pname, ops=None):
    """sum_X (aa')X[f_X] at a point with f_X = P0/y^4 + P1/y^3 + P2/y^2 + I/y + c ln x, no localization."""
    P = sp.Integer(0)
    Q = sp.Integer(0)
    basis = ['iy4', 'iy3', 'iy2', 'iy1', 'lnx']
    for X, coeffs in totals.items():
        if ops is not None and X not in ops:
            continue
        for (pref, hp, nb, nl, w) in OPS[X]:
            pv = F.at(F.pref[pref], pname)*H**hp
            for g, c in zip(basis, coeffs):
                if c != 0:
                    p0, q0 = F.pair_at(F.image(g, nb, nl), pname)
                    P += w*pv*c*p0
                    Q += w*pv*c*q0
    return P, Q


def direct_basis_values(F, pname):
    """Values of (aa')X[b] for all 11 operators X and the five basis functions b (for the inverse problem)."""
    basis = ['iy4', 'iy3', 'iy2', 'iy1', 'lnx']
    out = {}
    for X in OPNAMES:
        for j, g in enumerate(basis):
            P = sp.Integer(0)
            Q = sp.Integer(0)
            for (pref, hp, nb, nl, w) in OPS[X]:
                pv = F.at(F.pref[pref], pname)*H**hp
                p0, q0 = F.pair_at(F.image(g, nb, nl), pname)
                P += w*pv*p0
                Q += w*pv*q0
            out[(X, j)] = (P, Q)
    return out
