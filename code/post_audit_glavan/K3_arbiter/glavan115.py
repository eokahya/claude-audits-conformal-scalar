"""glavan115.py -- K3 helper: own transcription of the nonlocal part of Glavan, Miao, Prokopec, Woodard,
Phys. Rev. D 101, 106016 (2020), arXiv:2003.02549v2, Eq. (115), and two exact evaluators at x != x' (D = 4).

Provenance.  Post-audit comparison, made at the author's request after the audit was finished.  The paper was not
used during the audit.  The formulas below were read from renders of the arXiv v2 PDF at 150-400 dpi (printed
pages 11, 15 and 17-20).  The text extraction garbles the mathematics and was not used for any formula.

Transcription of (115) (renormalized self-mass of the rescaled field phi~, conformal coordinates):

  -i M~^2_ren(x;x') = kappa^2 d^2 d'^2 { [ ln(aa')/(96 pi^2) - alpha_fin ] i delta^4(x-x')/(aa') }
                    + kappa^2 H^2 d.d' { [ 19 ln(aa')/(96 pi^2) + beta_fin ] i delta^4(x-x') }
                    - kappa^2 H^2 grad.grad' { [ 5 ln(aa')/(16 pi^2) + gamma_fin ] i delta^4(x-x') }
                    - delta_fin kappa^2 H^4 a^2 i delta^4(x-x')                                   [local]
                    + kappa^2 d^2 d'^2/(384 pi^4) ( (1/(aa')) d^2 [ ln(mu^2 Dx^2)/Dx^2 ] )           [N1]
                    - kappa^2 H^2 (19 d^4 - 18 Lap d^2)/(384 pi^4) [ ln(mu^2 Dx^2)/Dx^2 ]            [N2]
                    + kappa^2 H^2 d^2 Lap/(16 pi^4) [ ( (1/2) ln(H^2 Dx^2/4) + 1 )/Dx^2 ]            [N3]

  The three nonlocal terms N1, N2, N3 are printed identically in the primitive result (99) (printed page 17);
  renormalization changes only the local terms.  At x != x' only N1 + N2 + N3 survive.

  (99) is the sum of the 4-point parts (41), (43), (46) (local) and the 3-point parts of Sec. 3.2: (60) aa
  (kinetic-kinetic), (81) ab+ba (mixed, i.e. the cross part) and (98) bb (conformal-conformal, purely local).
  Their nonlocal parts are transcribed in parts() (printed pp. 11 and 15), so the comparison can also be made part
  by part with the audit's KK, cross and CC shares.

Conventions of the paper (its Sec. 2, checked against the audit's): mostly-plus metric; a = -1/(H eta);
g = a^2 (eta + kappa h); phi = phi~/a^{D/2-1}; kappa^2 = 16 pi G; d^2 = eta^{mu nu} d_mu d_nu at x, d'^2 the same at
x', Lap = d_i d_i at x; Dx^2 = |x - x'|^2 - (|eta - eta'| - i eps)^2 (their (20)); -iM~^2 is defined by their (6),
the free expectation value of i dS/dphi~(x) i dS/dphi~(x') plus i d^2 S/dphi~ dphi~', which is the definition used
in the audit.  Their vertices (15)-(16), scalar propagator (20), gauge (21) and graviton propagator (22)-(28)
coincide with those of Papers A-C.

Evaluator 1 (exact rational functions; used for the identities and in check_K3_arbiter.py).  Every function in
N1-N3 depends on the spatial coordinates only through rho = |x - x'|^2, so the field is QQ(eta, eta', rho, H, c1, c2)
and Lap f(rho) = Lap' f(rho) = 6 f_rho + 4 rho f_rho,rho (exact for such functions in three space dimensions).
A function is a pair (P, Q) meaning P * l + Q, with l = ln|Dx^2| a formal logarithm, d l = d(Dx^2)/Dx^2, and
  ln(mu^2 Dx^2)  = l + c1,  c1 = ln mu^2           (plus the constant -/+ i pi of the Feynman prescription at
  ln(H^2 Dx^2/4) = l + c2,  c2 = ln(H^2/4)          timelike separation, which is also an additive constant).
The kernel must not contain l, c1 or c2; this is checked, so the evaluation holds at spacelike and timelike
separations.  1/(aa') = H^2 eta eta'.  Kernels are in units kappa^2/pi^4.

Evaluator 2 (exact Taylor jets; an independent route used in check_K3_glavan115.py).  The printed expressions are
expanded around a rational point in all eight Cartesian coordinates with the Jet class of the audit's G03 engine
(code/G03/g03lib.py, imported in place).  Derivatives are read off the jets; no radial reduction, no symbolic
differentiation.  ln(Dx^2) = ln(Dx0^2) + ln(1 + u) with u = (Dx^2 - Dx0^2)/Dx0^2; the constant ln(mu^2 Dx0^2)
(complex at timelike points) is carried as a separate coefficient that must vanish.
"""
import os
import importlib.util
from fractions import Fraction as Fr
from sympy import QQ
from sympy.polys.fields import field

KF, t, tp, rho, Hs, c1, c2 = field('t,tp,rho,H,c1,c2', QQ)
S = rho - (t - tp) ** 2                         # Dx^2 (x != x')
DETA = t - tp                                   # Delta eta
INV_AAP = Hs ** 2 * t * tp                      # 1/(aa') = H^2 eta eta'
ZERO = KF(0)


# ----------------------------------------------------------------------------------------- pair calculus
def d(f, v):
    """partial derivative of the pair f = (P, Q) = P l + Q with respect to the generator v."""
    P, Q = f
    return (P.diff(v), P * S.diff(v) / S + Q.diff(v))


def add(*fs):
    P, Q = ZERO, ZERO
    for f in fs:
        P, Q = P + f[0], Q + f[1]
    return (P, Q)


def scal(c, f):
    return (c * f[0], c * f[1])


def lap(f):
    """Lap = Lap' on functions of rho = |x - x'|^2: 6 d_rho + 4 rho d_rho^2."""
    return add(scal(6, d(f, rho)), scal(4 * rho, d(d(f, rho), rho)))


def box_x(f):
    """d^2 = -d_eta^2 + Lap at x."""
    return add(scal(-1, d(d(f, t), t)), lap(f))


def box_xp(f):
    """d'^2 = -d_eta'^2 + Lap' at x'."""
    return add(scal(-1, d(d(f, tp), tp)), lap(f))


# ----------------------------------------------------------------------------------------- the functions
LOG_MU = (1 / S, c1 / S)                       # ln(mu^2 Dx^2)/Dx^2
LAST = (1 / (2 * S), c2 / (2 * S) + 1 / S)     # ((1/2) ln(H^2 Dx^2/4) + 1)/Dx^2
LAST_NO_HALF = (1 / S, c2 / S + 1 / S)         # variant V2: (ln(H^2 Dx^2/4) + 1)/Dx^2


def terms(variant='printed'):
    """The three nonlocal terms of (115), units kappa^2/pi^4, as pairs.  Variants (deliberate misreadings, used
    only to show that the comparison is sensitive to the transcription):
      'printed'  as printed;
      'V1'       1/(aa') moved to the left of the outer d^2 d'^2 in N1;
      'V2'       the factor 1/2 in front of the logarithm in N3 dropped;
      'V3'       -18 Lap d^2 read as +18 Lap d^2 in N2."""
    inner = box_x(LOG_MU)                                              # d^2 [ln(mu^2 Dx^2)/Dx^2]
    if variant == 'V1':
        n1 = scal(INV_AAP, box_x(box_xp(inner)))
    else:
        n1 = box_x(box_xp(scal(INV_AAP, inner)))                       # d^2 d'^2 ((1/(aa')) d^2 [...])
    c18 = 18 if variant == 'V3' else -18
    n2 = add(scal(19, box_x(inner)), scal(c18, lap(inner)))            # (19 d^4 -/+ 18 Lap d^2)[...]
    n3 = box_x(lap(LAST_NO_HALF if variant == 'V2' else LAST))         # d^2 Lap [...]
    N1 = scal(QQ(1, 384), n1)
    N2 = scal(-Hs ** 2 / 384, n2)
    N3 = scal(Hs ** 2 / 16, n3)
    return {'N1': N1, 'N2': N2, 'N3': N3, 'total': add(N1, N2, N3)}


def parts():
    """Nonlocal parts of the three 3-point contributions of Glavan et al. Sec. 3.2 (units kappa^2/pi^4), read from
    printed pp. 11, 15 and 17.  Their first variation is split into a (kinetic, (15)) and b (conformal, (16)), the
    same split as the audit's kinetic and conformal vertices, so aa = KK, ab + ba = cross (3K + K3), bb = CC:
      (60) aa:     + H^2 d^2 Lap/16 [((1/2) ln(H^2 Dx^2/4) + 1)/Dx^2] - 3 H^2 d^2 (3 d^2 - 2 Lap)/128 [ln(mu^2 Dx^2)/Dx^2]
      (81) ab+ba:  + H^2/96 { d^2 d'^2/(4 H^2) ( (1/(aa')) d^2 [ln(mu^2 Dx^2)/Dx^2] ) + 2 d^2 d'^2 [ln(mu^2 Dx^2)/Dx^2] }
      (98) bb:     purely local, (kappa^2 H^2/(32 pi^2)) {(1/3) d^2 - (4/9) Lap + (2/3) H^2 a^2} i delta^4: nonlocal part 0."""
    inner = box_x(LOG_MU)
    aa = add(scal(Hs ** 2 / 16, box_x(lap(LAST))),
             scal(-3 * Hs ** 2 / 128, add(scal(3, box_x(inner)), scal(-2, lap(inner)))))
    abba = scal(Hs ** 2 / 96, add(scal(1 / (4 * Hs ** 2), box_x(box_xp(scal(INV_AAP, inner)))),
                                  scal(2, box_x(box_xp(LOG_MU)))))
    return {'aa (60)': aa, 'ab+ba (81)': abba, 'bb (98)': (ZERO, ZERO)}


def ours():
    """Corrected nonlocal kernel of the audit (T27 corrected output (5)), units kappa^2/pi^4:
       -2 [ H^2/Dx^6 + 1/(aa' Dx^8) + (15/4) H^2 Deta^2/Dx^8 ]."""
    return -2 * (Hs ** 2 / S ** 3 + INV_AAP / S ** 4 + QQ(15, 4) * Hs ** 2 * DETA ** 2 / S ** 4)


def ours_parts():
    """The audit's shares, units kappa^2/pi^4: kinetic (T24 (1)) -(H^2/256)[384/Dx^6 + 1920 Deta^2/Dx^8];
    cross (T26 (1) times kappa~/kappa) -(1/2)[H^2/Dx^6 + 4/(aa' Dx^8)]; CC 0 (T08, T12, G02)."""
    kk = -(QQ(3, 2) * Hs ** 2 / S ** 3 + QQ(15, 2) * Hs ** 2 * DETA ** 2 / S ** 4)
    x = -(QQ(1, 2) * Hs ** 2 / S ** 3 + 2 * INV_AAP / S ** 4)
    return {'KK': kk, 'cross': x, 'CC': ZERO}


BASIS = (('H^2/Dx^6', Hs ** 2 / S ** 3), ("1/(aa' Dx^8)", INV_AAP / S ** 4),
         ('H^2 Deta^2/Dx^8', Hs ** 2 * DETA ** 2 / S ** 4))


def flat_101():
    """Nonlocal part of the flat limit (101): kappa^2 d^6 [ln(mu^2 Dx^2)/Dx^2]/(384 pi^4), units kappa^2/pi^4."""
    return scal(QQ(1, 384), box_x(box_x(box_x(LOG_MU))))


# ----------------------------------------------------------------------------------------- checks and values
def is_rational_kernel(pair):
    """True if the pair has no formal logarithm and no dependence on the additive constants c1, c2."""
    P, Q = pair
    return P == 0 and Q.diff(c1) == 0 and Q.diff(c2) == 0


def _qq(v):
    v = Fr(v)
    return QQ(v.numerator, v.denominator)


def value_rho(fe, eta, etap, r2, H, cc1=0, cc2=0):
    """exact value (Fraction) of a field element at (eta, eta', rho = r2, H, c1, c2)."""
    vals = [_qq(eta), _qq(etap), _qq(r2), _qq(H), _qq(cc1), _qq(cc2)]
    q = fe.numer(*vals) / fe.denom(*vals)
    return Fr(int(q.numerator), int(q.denominator))


def value(fe, eta, xs, etap, xps, H, cc1=0, cc2=0):
    """exact value (Fraction) of a field element at the point pair (eta, xs), (eta', xps)."""
    r2 = sum((Fr(p) - Fr(q)) ** 2 for p, q in zip(xs, xps))
    return value_rho(fe, eta, etap, r2, H, cc1, cc2)


def decompose(fe):
    """Coefficients (alpha, beta, gamma) with fe = alpha H^2/Dx^6 + beta/(aa' Dx^8) + gamma H^2 Deta^2/Dx^8,
    determined from three generic points and then verified as an identity of rational functions.
    Returns (coefficients, identity_holds)."""
    import sympy as sp
    pts = [(Fr(-1, 3), Fr(-5, 9), Fr(26, 45), Fr(3, 2)), (Fr(-2, 7), Fr(-1, 2), Fr(7, 3), Fr(5, 4)),
           (Fr(-3, 2), Fr(-1, 5), Fr(31, 6), Fr(2, 3))]
    M = sp.Matrix([[sp.Rational(value_rho(b, *p)) for _, b in BASIS] for p in pts])
    rhs = sp.Matrix([sp.Rational(value_rho(fe, *p)) for p in pts])
    sol = M.LUsolve(rhs)
    co = [Fr(int(sp.Rational(s).p), int(sp.Rational(s).q)) for s in sol]
    recon = ZERO
    for c, (_, b) in zip(co, BASIS):
        recon = recon + _qq(c) * b
    return co, (fe - recon) == 0


# ----------------------------------------------------------------------------------------- evaluator 2: jets
def _load_g03():
    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.normpath(os.path.join(here, '..', '..', 'G03', 'g03lib.py'))
    spec = importlib.util.spec_from_file_location('g03lib_for_jets', path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class JetRoute:
    """Exact Taylor jets in the eight Cartesian coordinates (eta, x1, x2, x3 | eta', x1', x2', x3'), validity
    (4 | 2): enough for d^2 d'^2 d^2 (N1) and the fourth-order operators of N2, N3."""

    def __init__(self):
        self.J = _load_g03()
        self.groups = [(0, 1, 2, 3), (4, 5, 6, 7)]
        self.valid = (4, 2)
        self.one = self.J.Jet({(0,) * 8: Fr(1)}, self.groups, self.valid)

    def _var(self, k):
        m = [0] * 8
        m[k] = 1
        return self.J.Jet({tuple(m): Fr(1)}, self.groups, self.valid)

    @staticmethod
    def _bx(F):
        return -(F.d(0).d(0)) + F.d(1).d(1) + F.d(2).d(2) + F.d(3).d(3)

    @staticmethod
    def _bxp(F):
        return -(F.d(4).d(4)) + F.d(5).d(5) + F.d(6).d(6) + F.d(7).d(7)

    @staticmethod
    def _lap(F):
        return F.d(1).d(1) + F.d(2).d(2) + F.d(3).d(3)

    def evaluate(self, eta, xs, etap, xps, H, variant='printed'):
        """Returns (value, coefficient of ln(mu^2 Dx0^2), coefficient of ln(H^2 Dx0^2/4)) in units kappa^2/pi^4;
        the two coefficients must vanish."""
        H = Fr(H)
        c0 = [Fr(eta)] + [Fr(v) for v in xs] + [Fr(etap)] + [Fr(v) for v in xps]
        X = [self.one.scale(c0[k]) + self._var(k) for k in range(8)]
        s = (X[0] - X[4]) * (X[0] - X[4]) * (-1)
        for i in (1, 2, 3):
            s = s + (X[i] - X[4 + i]) * (X[i] - X[4 + i])
        s0 = s.value()
        delta = s - s0
        n = 6
        inv_s = self.J.compose([Fr((-1) ** k) / s0 ** (k + 1) for k in range(n + 1)], delta, self.one)
        harm = [sum(Fr(1, j) for j in range(1, k + 1)) for k in range(n + 1)]
        ln_over_s = self.J.compose([Fr(0)] + [Fr((-1) ** (k + 1)) * harm[k] / s0 ** (k + 1) for k in range(1, n + 1)],
                                   delta, self.one)                     # ln(Dx^2/Dx0^2)/Dx^2
        tt = (X[0] * X[4]).scale(H ** 2)                                # 1/(aa') = H^2 eta eta'
        # ln(mu^2 Dx^2)/Dx^2 = ln_over_s + C1 inv_s
        out = {}
        for lab, F in (('val', ln_over_s), ('C1', inv_s)):
            inner = self._bx(F)
            n1 = (tt * self._bx(self._bxp(inner))) if variant == 'V1' else self._bx(self._bxp(tt * inner))
            c18 = 18 if variant == 'V3' else -18
            n2 = self._bx(inner).scale(19) + self._lap(inner).scale(c18)
            out[lab] = Fr(1, 384) * n1.value() - H ** 2 / 384 * n2.value()
        # ((1/2) ln(H^2 Dx^2/4) + 1)/Dx^2 = (1/2) ln_over_s + inv_s + (1/2) C2 inv_s
        half = Fr(1) if variant == 'V2' else Fr(1, 2)
        F3 = ln_over_s.scale(half) + inv_s
        out['val'] += H ** 2 / 16 * self._bx(self._lap(F3)).value()
        out['C2'] = H ** 2 / 16 * self._bx(self._lap(inv_s.scale(half))).value()
        return out['val'], out['C1'], out['C2']

    def evaluate_parts(self, eta, xs, etap, xps, H):
        """Nonlocal parts of (60) (aa) and (81) (ab+ba) on jets, units kappa^2/pi^4.  Returns
        {'aa (60)': (value, coefficient of C1, coefficient of C2), 'ab+ba (81)': (value, coefficient of C1)}."""
        H = Fr(H)
        c0 = [Fr(eta)] + [Fr(v) for v in xs] + [Fr(etap)] + [Fr(v) for v in xps]
        X = [self.one.scale(c0[k]) + self._var(k) for k in range(8)]
        s = (X[0] - X[4]) * (X[0] - X[4]) * (-1)
        for i in (1, 2, 3):
            s = s + (X[i] - X[4 + i]) * (X[i] - X[4 + i])
        s0 = s.value()
        delta = s - s0
        n = 6
        inv_s = self.J.compose([Fr((-1) ** k) / s0 ** (k + 1) for k in range(n + 1)], delta, self.one)
        harm = [sum(Fr(1, j) for j in range(1, k + 1)) for k in range(n + 1)]
        ln_over_s = self.J.compose([Fr(0)] + [Fr((-1) ** (k + 1)) * harm[k] / s0 ** (k + 1) for k in range(1, n + 1)],
                                   delta, self.one)
        tt = (X[0] * X[4]).scale(H ** 2)
        res = {}
        aa = {}
        abba = {}
        for lab, F in (('val', ln_over_s), ('C1', inv_s)):
            inner = self._bx(F)
            aa[lab] = -3 * H ** 2 / 128 * (self._bx(inner).scale(3) + self._lap(inner).scale(-2)).value()
            abba[lab] = H ** 2 / 96 * (Fr(1) / (4 * H ** 2) * self._bx(self._bxp(tt * inner)).value()
                                       + 2 * self._bx(self._bxp(F)).value())
        aa['val'] += H ** 2 / 16 * self._bx(self._lap(ln_over_s.scale(Fr(1, 2)) + inv_s)).value()
        aa['C2'] = H ** 2 / 16 * self._bx(self._lap(inv_s.scale(Fr(1, 2)))).value()
        res['aa (60)'] = (aa['val'], aa['C1'], aa['C2'])
        res['ab+ba (81)'] = (abba['val'], abba['C1'])
        return res
