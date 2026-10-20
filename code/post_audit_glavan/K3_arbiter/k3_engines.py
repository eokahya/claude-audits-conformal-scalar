"""k3_engines.py -- K3 helper: the audit's direct-evaluation engines, imported in place (not copied, not modified),
and the K3 point set.

Every engine evaluates the one-loop self-mass of the rescaled field phi~ = a phi at D = 4 and x != x' from the
DEFINITION, -iM~^2 = < i dS/dphi~(x) i dS/dphi~(x') >_0 + < i d^2 S/dphi~(x) dphi~(x') >_0 (A (13) = B (13); the
same as Glavan et al. (6)).  At x != x' only the first term contributes: the 4-point term and the counterterms are
proportional to delta^4(x - x') and its derivatives.  S_3 contains the conformal vertex -kappa~ phi~^2 R1
(kappa~ = (D-2) kappa/(8(D-1)) = kappa/12) and the kinetic vertex (kappa/2) P^{mn} d_m phi~ d_n phi~
(P = h - eta h/2), so the kernel has four parts: CC (weight kappa~^2), KK (kappa^2) and the two cross orderings
3K and K3 (kappa kappa~ each).  Propagators at D = 4 (units N = H^2/(16 pi^2)):
    iDelta_A = 4/y - 2 ln y + const + 2 ln(aa'),   iDelta_B = iDelta_C = 4/y,   iDelta_cf = aa' 4/y.
All kernels below are returned in units kappa^2 N^2 = kappa^2 H^4/(4 pi)^4 (kappa = 1, kappa~ = 1/12, H = 3/2).

Engines (paths relative to code/):
  G02/g02lib.py   DirectKernel: CC from the Euler-Lagrange vertex of A (22), sympy differentiation in all eight
                  coordinates, exact rationals.  The point table is supplied by replacing g02lib.point_coords.
  G03/g03lib.py   kinetic vertex of B (21) by Euler-Lagrange; direct_kernel: KK on exact Taylor jets.
  G04/g04lib.py   vertices of B (19) and B (21); cross_kernel: 3K and K3 on exact jets.  pair_kernel also gives
                  CC and KK on the same jets (second route for those parts).
  T27/canon.py    symbolic direct kernels in (a, a', y) from the nine terms of B (62) (KK) and the twelve terms of
                  B (104) (cross), code copied there from T24/T26.  (62) and (104) equal the definition exactly
                  (G03 E6, G04 E3, G11 E1).
  G11/g11lib.py   Engine4: an independent D = 4 engine (no code shared with the T or G folders): CC, 3K, K3, KK.
"""
import os
import importlib.util
from fractions import Fraction as Fr
from math import factorial
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.path.normpath(os.path.join(HERE, '..', '..'))
D = 4
H = Fr(3, 2)
KT = Fr(1, 12)                      # kappa~/kappa at D = 4


def _load(modname, relpath):
    path = os.path.join(CODE, relpath)
    spec = importlib.util.spec_from_file_location(modname, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ------------------------------------------------------------------------------------------------ points
XP1, AP1 = (Fr(1, 7), Fr(-2, 5), Fr(3, 11)), Fr(6, 5)      # the audit's x' (G02, G03, G04, G11)
XP2, AP2 = (Fr(-1, 3), Fr(1, 6), Fr(2, 9)), Fr(5, 2)       # a second x'
_P = [  # name, note, a, a', x', Delta x (spatial x - x')
    ('P1', 'audit point', Fr(2), AP1, XP1, (Fr(1, 2), Fr(-1, 3), Fr(2, 5))),
    ('P2', 'audit point', Fr(1), AP1, XP1, (Fr(1, 3), Fr(1, 5), Fr(-1, 4))),
    ('P3', 'audit point, x earlier than x\'', Fr(1, 3), AP1, XP1, (Fr(2), Fr(-3, 2), Fr(5, 4))),
    ('S4', 'near the light cone', Fr(2), AP1, XP1, (Fr(1, 6), Fr(1, 7), Fr(1, 15))),
    ('S5', 'large separation, y > 4', Fr(1, 10), AP1, XP1, (Fr(6), Fr(4), Fr(3))),
    ('S6', 'second x\'', Fr(3, 4), AP2, XP2, (Fr(1, 2), Fr(2, 3), Fr(-1, 4))),
    ('T1', 'G02 timelike point, future', Fr(2), AP1, XP1, (Fr(1, 10), Fr(0), Fr(1, 20))),
    ('P4', 'G11 timelike point, future', Fr(3), AP1, XP1, (Fr(1, 10), Fr(1, 12), Fr(-1, 8))),
    ('T2', 'past', Fr(1, 2), AP1, XP1, (Fr(1, 3), Fr(1, 4), Fr(-1, 5))),
    ('T3', 'future', Fr(4), AP1, XP1, (Fr(1, 5), Fr(-1, 7), Fr(1, 6))),
    ('T4', 'near the light cone', Fr(2), AP1, XP1, (Fr(1, 6), Fr(1, 8), Fr(1, 20))),
    ('T5', 'large separation, past', Fr(1, 10), AP1, XP1, (Fr(1), Fr(2), Fr(2))),
    ('T6', 'second x\', future', Fr(5), AP2, XP2, (Fr(1, 20), Fr(-1, 30), Fr(1, 25))),
]


class Pt:
    def __init__(self, name, note, a, ap, xps, dx):
        self.name, self.note, self.a, self.ap = name, note, Fr(a), Fr(ap)
        self.xps = tuple(Fr(v) for v in xps)
        self.dx = tuple(Fr(v) for v in dx)
        self.xs = tuple(p + q for p, q in zip(self.xps, self.dx))
        self.eta = -1 / (H * self.a)
        self.etap = -1 / (H * self.ap)
        self.deta = self.eta - self.etap
        self.r2 = sum(v * v for v in self.dx)
        self.s = self.r2 - self.deta ** 2                   # Dx^2
        self.y = self.a * self.ap * H ** 2 * self.s
        self.kind = 'spacelike' if self.s > 0 else 'timelike'


POINTS = [Pt(*p) for p in _P]


# ------------------------------------------------------------------------------------------------ targets
def ours(pt):
    """(i) corrected nonlocal kernel, T27 corrected output (5):
       -(2 kappa^2/pi^4)[H^2/Dx^6 + 1/(aa' Dx^8) + (15/4) H^2 Deta^2/Dx^8], in units kappa^2 N^2 (factor 256/H^4)."""
    s = pt.s
    br = H ** 2 / s ** 3 + 1 / (pt.a * pt.ap * s ** 4) + Fr(15, 4) * H ** 2 * pt.deta ** 2 / s ** 4
    return -2 * br * 256 / H ** 4


def closed_KK(pt):
    """T24 (1): -iM~^2_KK/(kappa^2 N^2) = -H^4 [384 (aa')^3/y^3 + 1920 (aa')^2 (a-a')^2/y^4]."""
    p = pt.a * pt.ap
    return -H ** 4 * (384 * p ** 3 / pt.y ** 3 + 1920 * p ** 2 * (pt.a - pt.ap) ** 2 / pt.y ** 4)


def closed_X(pt):
    """T26 (1) times kappa~/kappa: cross part in units kappa^2 N^2 = KT x (-1536 H^4 (aa')^3 (y + 4)/y^4)."""
    p = pt.a * pt.ap
    return KT * (-1536 * H ** 4 * p ** 3 * (pt.y + 4) / pt.y ** 4)


# ------------------------------------------------------------------------------------------------ G02
class RouteG02:
    """CC part from A (13) + A (22) with g02lib.DirectKernel (kappa~ = 1 there; multiplied by kappa~^2 here)."""

    def __init__(self):
        self.L = _load('g02lib', os.path.join('G02', 'g02lib.py'))
        assert self.L.H == sp.Rational(3, 2)
        self._coords = {}
        self.L.point_coords = lambda name: self._coords[name]       # supply the K3 point table
        self.K = self.L.DirectKernel()
        assert self.K.vertex_check == 0
        self.comps = self.K.comps_standard()

    def cc(self, pt):
        R = lambda q: sp.Rational(q.numerator, q.denominator)
        self._coords[pt.name] = tuple(R(v) for v in (pt.eta,) + pt.xs + (pt.etap,) + pt.xps)
        kd, contribs = self.K.kernel_definition(self.comps, pt.name)
        big = max(abs(c) for c in contribs) * abs(self.K.iDcf(pt.name))
        kd = sp.Rational(kd)
        return Fr(int(kd.p), int(kd.q)) * KT ** 2, Fr(int(sp.Rational(big).p), int(sp.Rational(big).q)) * KT ** 2


# ------------------------------------------------------------------------------------------------ jets (G03, G04)
def _jets(L, pt, caps, nmax):
    pb = L.Point(D, H, pt.a, pt.ap, pt.xs, pt.xps, mode='bi', caps=caps)
    y0 = pb.y0
    assert y0 == pt.y
    F4 = pb.fy([4 * (-1) ** k * factorial(k) / y0 ** (k + 1) for k in range(nmax + 1)])                # 4/y
    lny = pb.fy([0] + [Fr((-1) ** (k + 1) * factorial(k - 1)) / y0 ** k for k in range(1, nmax + 1)])  # ln(y/y0)
    lnaa = pb.ln_aap_nc()                                                                            # ln(aa'/a0a0')
    G = pb.aap_pow(1) * F4                                                                           # aa' 4/y
    return pb, F4, lny, lnaa, G


def _assemble(kfun, pb, F4, lny, lnaa):
    """kernel = [1/y parts of A, B, C] - 2 [ln y part of A] + 2 [ln(aa') part of A]; the constant of iDelta_A
    multiplies k_one, which must vanish (it carries ln y0 - ln(a0 a0'), and -/+ i pi at timelike points)."""
    zero = pb.one.scale(0)
    k1 = kfun(F4, F4, F4)
    kl = kfun(lny, zero, zero)
    ka = kfun(lnaa, zero, zero)
    k0 = kfun(pb.one, zero, zero)
    return k1, kl, ka, k0


class RouteG03:
    """KK part from B (13) + B (21) with g03lib.direct_kernel (kappa = 1)."""

    def __init__(self):
        self.L = _load('g03lib', os.path.join('G03', 'g03lib.py'))
        self.terms, resid = self.L.kinetic_vertex(D)
        assert resid == 0
        self.T = self.L.tensors(D)

    def kk(self, pt):
        pb, F4, lny, lnaa, G = _jets(self.L, pt, (2, 2), 4)
        kf = lambda JA, JB, JC: self.L.direct_kernel(D, self.terms, self.T, {'A': JA, 'B': JB, 'C': JC}, G)
        k1, kl, ka, k0 = _assemble(kf, pb, F4, lny, lnaa)
        val = sum(k1.values()) - 2 * kl['A'] + 2 * ka['A']
        return val, k0['A']


class RouteG04:
    """3K and K3 from B (13) + B (19) + B (21) with g04lib.cross_kernel (kappa = 1, kappa~ = 1/12 in the vertex);
    CC and KK from g04lib.pair_kernel on the same jets."""

    def __init__(self):
        self.L = _load('g04lib', os.path.join('G04', 'g04lib.py'))
        self.T = self.L.tensors(D)
        self.tC, rC, _, _ = self.L.vertex_terms(D, 'C', KT)
        self.tK, rK, _, _ = self.L.vertex_terms(D, 'K', 1)
        assert rC == 0 and rK == 0

    def parts(self, pt):
        pb, F4, lny, lnaa, G = _jets(self.L, pt, (3, 3), 6)
        out, const = {}, {}
        cross = lambda JA, JB, JC: self.L.cross_kernel(D, self.tC, self.tK, self.T, {'A': JA, 'B': JB, 'C': JC}, G)
        k1, kl, ka, k0 = _assemble(cross, pb, F4, lny, lnaa)
        for o in ('3K', 'K3'):
            out[o] = sum(k1[o].values()) - 2 * kl[o]['A'] + 2 * ka[o]['A']
            const[o] = k0[o]['A']
        for lab, (t1, t2) in (('CC', (self.tC, self.tC)), ('KK', (self.tK, self.tK))):
            pk = lambda JA, JB, JC: self.L.pair_kernel(D, t1, t2, self.T, {'A': JA, 'B': JB, 'C': JC}, G)
            k1, kl, ka, k0 = _assemble(pk, pb, F4, lny, lnaa)
            out[lab] = sum(k1.values()) - 2 * kl['A'] + 2 * ka['A']
            const[lab] = k0['A']
        return out, const


# ------------------------------------------------------------------------------------------------ T27 canon
class RouteT27:
    """Symbolic KK (nine terms of B (62), per kappa^2) and cross (twelve terms of B (104), per kappa kappa~) from
    code/T27/canon.py (H = 1 there; the kernel in units N^2 scales as H^4)."""

    def __init__(self):
        self.C = _load('t27_canon', os.path.join('T27', 'canon.py'))
        kn, kl = self.C.kinetic_direct_kernel()
        xn, xl = self.C.cross_direct_kernel()
        self.KK = self.C.tidy(kn + kl)
        self.X = self.C.tidy(xn + xl)
        for e in (self.KK, self.X):
            assert not e.has(sp.log), 'logarithm left in a direct kernel'
            assert e.free_symbols <= {self.C.u, self.C.v, self.C.Y}

    def canonical_total(self):
        """canonical form of KK + (1/12) cross (H = 1, units kappa^2 N^2), and of the target (i)."""
        c = self.C.canon_add(self.C.canonical(self.KK), self.C.canonical(self.X), sp.Rational(1, 12))
        Y = self.C.Y
        target = {'pp': 3328 / Y ** 4 - 512 / Y ** 3, 'ps': -1920 / Y ** 4, 'ss': sp.Integer(0)}
        return c, target, self.C.is_zero_canon(self.C.canon_diff(c, target))

    def parts(self, pt):
        R = lambda q: sp.Rational(q.numerator, q.denominator)
        sub = {self.C.u: R(pt.a), self.C.v: R(pt.ap), self.C.Y: R(pt.y)}
        h4 = H ** 4
        kk = sp.Rational(self.KK.subs(sub))
        x = sp.Rational(self.X.subs(sub))
        return {'KK': Fr(int(kk.p), int(kk.q)) * h4, 'X': Fr(int(x.p), int(x.q)) * h4 * KT}


# ------------------------------------------------------------------------------------------------ G11
class RouteG11:
    """All four parts from g11lib.Engine4 (kappa = 1, kappa~ = 1/12), with exact log placeholders."""

    def __init__(self):
        self.L = _load('g11lib', os.path.join('G11', 'g11lib.py'))
        self.E = self.L.Engine4(sp.Rational(3, 2))

    def parts(self, pt):
        R = lambda q: sp.Rational(q.numerator, q.denominator)
        self.E.set_point(R(pt.eta), R(pt.etap), tuple(R(v) for v in pt.dx))
        kt = sp.Rational(1, 12)
        out, logs_zero = {}, True
        for lab, v in (('CC', self.E.K_CC(kt)), ('3K', self.E.K_3K(kt)), ('K3', self.E.K_K3(kt)), ('KK', self.E.K_KK())):
            r0, co = self.L.log_split(v)
            logs_zero = logs_zero and all(c == 0 for c in co.values())
            r0 = sp.Rational(r0)
            out[lab] = Fr(int(r0.p), int(r0.q))
        return out, logs_zero
