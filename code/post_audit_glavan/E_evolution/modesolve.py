"""modesolve.py -- task E helper: exact one-loop correction u~1 of the rescaled-frame mode equation for a source.

Purpose
    Solve  (d_eta^2 + k^2) u~1 = Sigma(eta)  with zero data at eta0 (retarded Green function sin(k(eta-eta'))/k)
    and return the relative correction F = u~1/u~0, u~0 = u0 e^{-ik eta}:
        F(eta) = [ e^{2ik eta} I_-(eta) - I_+(eta) ] / (2ik),   I_-+(eta) = int_{eta0}^{eta} e^{-+ik eta'} Sigma(eta') d eta'.
    This is the audit's route of code/G12/check_G12c_endtoend.py (conformal-time form of C (26) with the corrected
    operator; equivalent to [d_t^2 + H d_t + k^2/a^2] u~1 = R, R = eta^2 Sigma, H = 1).
    Units (H = 1): Sigma in kappa^2 u0/(16 pi^2), F in kappa^2 H^2/(4 pi)^2 (= G H^2/pi).

Closed forms (derived in README.md, section 'Method'; t = -eta = 1/a, t0 = -eta0, E(t) = Ci(2kt) + i Si(2kt)):
    unit constant physical-time source R = U (Sigma = U/eta^2; the H^4 a^2 structure S3):
        F_const = (e^{2ik(eta-eta0)} - 1)/(2ik eta0) - e^{2ik eta} [E(t) - E(t0)]  ->  ln a + const   (a -> oo)
    Sigma = (ik/eta) U (R = -(ik/a) U):
        F_inv = (1/2) [ e^{2ik eta} (E(t) - E(t0)) - ln(t/t0) ]                    ->  const          (a -> oo)
    Every other source used in task E is bounded in eta and is integrated numerically (cumulative quadrature in
    tau = ln a, segment length <= 0.25, mpmath tanh-sinh).

Functions
    F_const(eta, k, eta0), F_inv(eta, k, eta0)
    cumulative(sigma, k, eta0, Ns, h=0.25)   F at the e-fold numbers Ns (sorted, N > ln(-1/eta0)) for a bounded source
    fit_lna(vals, avals)                     exact fit g ln a + C + (c1 + c2 ln a)/a + c3/a^2 through five points
Expected result: no output when imported.
"""
import mpmath as mp


def _E(t, kv):
    return mp.ci(2*kv*t) + 1j*mp.si(2*kv*t)


def F_const(ev, kv, e0):
    ev, kv, e0 = mp.mpf(ev), mp.mpf(kv), mp.mpf(e0)
    return (mp.expj(2*kv*(ev - e0)) - 1)/(2j*kv*e0) - mp.expj(2*kv*ev)*(_E(-ev, kv) - _E(-e0, kv))


def F_inv(ev, kv, e0):
    ev, kv, e0 = mp.mpf(ev), mp.mpf(kv), mp.mpf(e0)
    return (mp.expj(2*kv*ev)*(_E(-ev, kv) - _E(-e0, kv)) - mp.log(ev/e0))/2


def cumulative(sigma, kv, e0, Ns, h=0.25):
    """F(N) for N in Ns (sorted, all > ln(-1/e0)); sigma(eta) bounded (complex mpf); zero data at eta0 = e0."""
    kv, e0 = mp.mpf(kv), mp.mpf(e0)
    t_start = -mp.log(-e0)                               # tau = ln a at eta0
    Im = mp.mpc(0)
    Ip = mp.mpc(0)
    out = []
    t_prev = t_start
    for N in Ns:
        N = mp.mpf(N)
        assert N > t_prev - mp.mpf('1e-30')
        nseg = max(1, int(mp.ceil((N - t_prev)/h)))
        edges = [t_prev + (N - t_prev)*j/nseg for j in range(nseg + 1)]
        for a_, b_ in zip(edges[:-1], edges[1:]):
            fm = lambda tau: mp.expj(kv*mp.exp(-tau))*sigma(-mp.exp(-tau))*mp.exp(-tau)     # e^{-ik eta'}, eta' = -e^{-tau}
            fp = lambda tau: mp.expj(-kv*mp.exp(-tau))*sigma(-mp.exp(-tau))*mp.exp(-tau)
            Im += mp.quad(fm, [a_, b_])
            Ip += mp.quad(fp, [a_, b_])
        t_prev = N
        ev = -mp.exp(-N)
        out.append((mp.expj(2*kv*ev)*Im - Ip)/(2j*kv))
    return out


def fit_lna(vals, avs):
    """exact fit f(a) = g ln a + C + c1/a + c2 ln a/a + c3/a^2 through five points; returns (g, C)"""
    A = mp.matrix([[mp.log(x), 1, 1/x, mp.log(x)/x, 1/x**2] for x in avs])
    sol = mp.lu_solve(A, mp.matrix(vals))
    return sol[0], sol[1]
