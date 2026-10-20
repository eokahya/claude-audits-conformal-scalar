"""make_figure.py -- task E: figure of the one-loop relative correction to the conformally coupled mode function
versus the number of e-folds, for the three inputs.

Purpose
    mode_evolution.png and mode_evolution.pdf (this folder):
      (a) |u~1/u~0| for G H^2 = 1e-10 versus N = ln a, log scale (u~1 contains the factor kappa^2):
          (1a) Paper C (56) = Erratum (6) with (44), as printed (late-time form);
          (1b) C's printed Tables VIII-X with the corrected operator and sign, plus C (43)'s printed local terms;
          (1c) C's printed input Tables I-III with all later steps corrected (k -> 0), plus the same local terms;
          (2)  GMPW (115), exact solution at k = H a(eta_i) for delta_fin = -1/(24 pi^2) (no bare phi^2 R^2 term) and 0;
          (3)  the audit's corrected result for the corresponding c3 = 0 and c3 = -1/(24 pi^2) (markers).
      (b) Re(u~1/u~0) in units kappa^2 H^2/(4pi)^2 versus N: (2) and (3) for three constant choices (slopes +2/3, 0,
          -2/3).
    Note: a u_CC sqrt(2k) e^{ik eta} = 1 + u~1/u~0 (u~1 = the one-loop part of u~, proportional to kappa^2), so the
    plotted relative correction is also the relative deviation of the physical-frame mode times a from its tree value.
    Labels and font sizes revised by the referee of the post-audit comparison (20 Oct 2026): panel (a) and the footer
    now use the same normalization as panel (b) and the tables; the computed values are unchanged.

Method
    (1): the late-time forms derived in check_E1_paperC.py (Delta c3 = Delta c4 = 0).
    (2), (3): exact retarded solution of the conformal-time equation (modesolve.py conventions), memory from a = 1,
    zero data at a0 = 1.25; nonlocal sources exactly in k (gmpw115.sigma_nl_num, audit flat representation
    gmpw115.sigma_flat_num); the beta ln(aa') and H^4 a^2 sources in closed form (F_inv, F_const); bounded sources by
    16-point Gauss-Legendre per segment (segments 0.25 e-folds up to N = 5, 1 e-fold up to N = 25); beyond N = 25 the
    integrals are frozen (neglected contributions < 1e-9 of the plotted values).  The audit source is the flat
    representation plus its contact terms from check_E3 (x = k/a: S_tot - (19i/3) x + (-10 ln a - 65/6) x^2, the last
    constant matched to gamma_fin = 0, mu = H/2).  Requires matplotlib (only for drawing).

Expected result
    Prints the late-time values used in the figure: F(N = 60) for delta_fin = 0 equals C = -22.146 - 60.198i
    (k = H, a0 = 1.25), and the (2)-(3) difference is below 1e-12 everywhere.  Writes the PNG and PDF.
Runtime: about 5 s.
"""
import os
import sys
import time
import mpmath as mp
import sympy as sp

t_start = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
import gmpw115 as G                  # noqa: E402
import modesolve as MS               # noqa: E402

mp.mp.dps = 30
K = mp.mpf(1)
E0 = mp.mpf('-0.8')
N0 = -mp.log(-E0)
N_INT = mp.mpf(25)

# ------------------------------------------------------------------------------------------------ numerics
import numpy as np                  # noqa: E402  (nodes only; matplotlib depends on numpy)
_x, _w = np.polynomial.legendre.leggauss(16)
GL_X = [mp.mpf(float(v)) for v in _x]
GL_W = [mp.mpf(float(v)) for v in _w]


def segments(N_end):
    edges = [N0]
    while edges[-1] < N_end - mp.mpf('1e-12'):
        h = mp.mpf('0.25') if edges[-1] < 5 else mp.mpf(1)
        edges.append(min(edges[-1] + h, N_end))
    return edges


def cumulative_frozen(sigma, Ns):
    """F(N) for sorted Ns; integrals I_-+ accumulated by Gauss-Legendre up to min(N, N_INT), frozen beyond N_INT"""
    edges = segments(N_INT)
    cum = [(N0, mp.mpc(0), mp.mpc(0))]
    Im = mp.mpc(0)
    Ip = mp.mpc(0)
    for a_, b_ in zip(edges[:-1], edges[1:]):
        half, mid = (b_ - a_)/2, (b_ + a_)/2
        for xg, wg in zip(GL_X, GL_W):
            tau = mid + half*xg
            ev = -mp.exp(-tau)
            s = sigma(ev)*mp.exp(-tau)*half*wg
            Im += mp.expj(-K*ev)*s
            Ip += mp.expj(K*ev)*s
        cum.append((b_, Im, Ip))
    out = []
    for N in Ns:
        N = mp.mpf(N)
        if N >= N_INT:
            _, Im_, Ip_ = cum[-1]
        else:
            # integrate from the last edge below N
            j = max(i for i, c in enumerate(cum) if c[0] <= N)
            t_a, Im_, Ip_ = cum[j]
            if N > t_a:
                half, mid = (N - t_a)/2, (N + t_a)/2
                for xg, wg in zip(GL_X, GL_W):
                    tau = mid + half*xg
                    ev = -mp.exp(-tau)
                    s = sigma(ev)*mp.exp(-tau)*half*wg
                    Im_ += mp.expj(-K*ev)*s
                    Ip_ += mp.expj(K*ev)*s
        ev = -mp.exp(-N)
        out.append((mp.expj(2*K*ev)*Im_ - Ip_)/(2j*K))
    return out


Ns_a = [N0 + mp.mpf('0.02')] + [mp.mpf(j)/4 for j in range(1, 241)]     # up to N = 60
Ns_a = sorted(set([n for n in Ns_a if n > N0]))
print('E figure: exact solutions at k = H a(eta_i), a0 = 1.25 (eta0 = -0.8), memory from a = 1')
F_nl = cumulative_frozen(lambda e: G.sigma_nl_num(e, K), Ns_a)
F_flat = cumulative_frozen(lambda e: G.sigma_flat_num(e, K), Ns_a)
F_gln = cumulative_frozen(lambda e: 10*K**2*mp.log(-e)*mp.expj(-K*e), Ns_a)
F_x2 = cumulative_frozen(lambda e: K**2*mp.expj(-K*e), Ns_a)
F_c = [MS.F_const(-mp.exp(-N), K, E0) for N in Ns_a]
F_b = [mp.mpf(19)/3*MS.F_inv(-mp.exp(-N), K, E0) for N in Ns_a]


def F_gmpw(dh):
    """GMPW (115): nonlocal + beta ln(aa') + gamma ln(aa') + gamma_fin (0) + delta_fin (dh = 16 pi^2 delta_fin)"""
    return [F_nl[i] + F_b[i] + F_gln[i] - dh*F_c[i] for i in range(len(Ns_a))]


def F_audit(S_tot):
    """audit: flat representation + contact terms S_tot - (19i/3) x + (-10 ln a - 65/6) x^2 (check_E3, part D)"""
    return [F_flat[i] + S_tot*F_c[i] + F_b[i] + F_gln[i] - mp.mpf(65)/6*F_x2[i] for i in range(len(Ns_a))]


choices = [(-mp.mpf(2)/3, mp.mpf(2)/3, 'zero bare counterterm', r'$\delta_{\rm fin}=-1/(24\pi^2)\ \Leftrightarrow\ c_3=0$'),
           (mp.mpf(0), mp.mpf(0), 'no induced mass', r'$\delta_{\rm fin}=0\ \Leftrightarrow\ c_3=-1/(24\pi^2)$'),
           (mp.mpf(2)/3, -mp.mpf(2)/3, 'opposite sign', r'$\delta_{\rm fin}=+1/(24\pi^2)\ \Leftrightarrow\ c_3=-1/(12\pi^2)$')]
sols = {}
for dh, S, lab, tex in choices:
    fg, fa = F_gmpw(dh), F_audit(S)
    sols[lab] = (fg, fa)
    diff = max(abs(fg[i] - fa[i]) for i in range(len(Ns_a)))
    print(f'   {lab:22s} dh = {mp.nstr(dh, 4):6s} S_tot = {mp.nstr(S, 4):6s}  max |F_GMPW - F_audit| = {mp.nstr(diff, 3)};'
          f'  F(N = 30) = {mp.nstr(fg[Ns_a.index(mp.mpf(30))], 8)};  F(N = 60) = {mp.nstr(fg[-1], 8)}')
    assert diff < mp.mpf('1e-12')
C0 = sols['no induced mass'][0][-1]
print(f'   late-time constant for delta_fin = 0 (k = H, a0 = 1.25): C = {mp.nstr(C0, 6)}  '
      f'(check_E2 component constants sum to -22.146 - 60.198i)')
assert abs(C0 - mp.mpc('-22.1456', '-60.1983')) < 2e-3

# ------------------------------------------------------------------------------------------------ Paper C forms
pi = mp.pi
f1a = lambda N: mp.mpf(1201)/160*mp.exp(N)*N - mp.mpf(50033)/960*mp.exp(N) + mp.mpf(3)/4*N
f1b = lambda N: -mp.mpf(1201)/80*mp.exp(N)*N + mp.mpf(13409)/120*mp.exp(N) + mp.mpf(45)/4*N - 6*N**2
f1c = lambda N: (-mp.mpf(1)/80*mp.exp(N)*N + mp.mpf(433)/40*mp.exp(N) + mp.mpf(4349)/240*N**3 - mp.mpf(36239)/480*N**2
                 + (mp.mpf(5399)/40 - 749*pi**2/120)*N + mp.mpf(45)/4*N - 6*N**2)

# ------------------------------------------------------------------------------------------------ drawing
import matplotlib                   # noqa: E402
matplotlib.use('Agg')
import matplotlib.pyplot as plt     # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

INK, INK2, MUTED, GRID, BASE = '#0b0b0b', '#52514e', '#898781', '#e1e0d9', '#c3c2b7'
BLUE, ORANGE, AQUA = '#2a78d6', '#eb6834', '#1baf7a'          # reference palette slots 1-3 (validated, light)
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans'], 'mathtext.fontset': 'dejavusans',
                     'font.size': 11.5, 'axes.edgecolor': BASE, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.titlecolor': INK, 'legend.frameon': False})
GH2 = mp.mpf('1e-10')
scale = float(GH2/pi)                     # kappa^2 H^2/(4 pi)^2 = G H^2/pi

fig, (axa, axb) = plt.subplots(1, 2, figsize=(12.6, 5.6), gridspec_kw={'width_ratios': [1.15, 1]})
for ax in (axa, axb):
    ax.grid(True, color=GRID, linewidth=0.7)
    ax.set_axisbelow(True)
    for sp_ in ('top', 'right'):
        ax.spines[sp_].set_visible(False)

# panel (a)
Nc = np.linspace(2, 60, 1200)
for f, ls, lab in ((f1a, '-', '(1a) Paper C (56) = Erratum (6), with (44): as printed'),
                   (f1b, (0, (6, 3)), "(1b) C's printed Tables VIII–X, corrected operator and sign"),
                   (f1c, (0, (1.2, 2.2)), "(1c) C's printed input Tables I–III, all later steps corrected ($k\\to0$)")):
    axa.plot(Nc, [scale*abs(float(f(mp.mpf(float(n))))) for n in Nc], color=ORANGE, lw=1.8, ls=ls, label=lab)
Nf = [float(n) for n in Ns_a]
for lab, ls in (('zero bare counterterm', '-'), ('no induced mass', (0, (6, 3)))):
    fg, fa = sols[lab]
    axa.plot(Nf, [scale*abs(complex(v)) for v in fg], color=BLUE, lw=1.8, ls=ls)
    idx = [i for i, n in enumerate(Ns_a) if abs(n/4 - int(n/4)) < 1e-9 and n >= 4]
    axa.plot([Nf[i] for i in idx], [scale*abs(complex(fa[i])) for i in idx], ls='none', marker='o', ms=6.5,
             mfc=AQUA, mec='white', mew=1.4)
axa.axhline(1, color=MUTED, lw=1.0, ls=(0, (4, 3)))
axa.text(59.5, 2.2, 'one loop = tree', ha='right', va='bottom', color=INK2, fontsize=10.5)
axa.annotate('C (58): breakdown at N ≈ 19.6', xy=(19.6, 1), xytext=(24, 1e-5), color=INK2, fontsize=10.5,
             arrowprops=dict(arrowstyle='-', color=MUTED, lw=0.8))
axa.text(59.5, 6e-10, '(2) = (3), both constant choices: about $2\\times10^{-9}$ for all N\n'
         '(set by the constant C(k); the secular part grows only like ln a, see (b))', ha='right', va='top',
         color=INK2, fontsize=10)
axa.set_yscale('log')
axa.set_ylim(1e-12, 1e24)
axa.set_xlim(0, 60)
axa.set_xlabel('number of e-folds  N = ln a')
axa.set_ylabel(r'$|\tilde u_1/\tilde u_0|$   for  $GH^2=10^{-10}$')
axa.set_title('(a) Relative one-loop correction, all three inputs', loc='left', fontsize=12.5)
handles = [Line2D([], [], color=ORANGE, lw=1.8, ls='-'), Line2D([], [], color=ORANGE, lw=1.8, ls=(0, (6, 3))),
           Line2D([], [], color=ORANGE, lw=1.8, ls=(0, (1.2, 2.2))),
           Line2D([], [], color=BLUE, lw=1.8, ls='-'), Line2D([], [], color=BLUE, lw=1.8, ls=(0, (6, 3))),
           Line2D([], [], ls='none', marker='o', ms=6.5, mfc=AQUA, mec='white', mew=1.4)]
labels = ['(1a) Paper C (56) = Erratum (6), with (44), as printed',
          "(1b) C's printed Tables VIII–X, corrected operator and sign",
          "(1c) C's printed input Tables I–III, later steps corrected ($k\\to0$)",
          r'(2) GMPW (115), $\delta_{\rm fin}=-1/(24\pi^2)$ (no bare $\phi^2R^2$ term)',
          r'(2) GMPW (115), $\delta_{\rm fin}=0$ (no induced mass)',
          r'(3) audit, corresponding $c_3=0$ and $c_3=-1/(24\pi^2)$']
axa.legend(handles, labels, loc='upper left', fontsize=10, handlelength=2.6)

# panel (b)
Nb_max = 30
ib = [i for i, n in enumerate(Ns_a) if n <= Nb_max]
for (dh, S, lab, tex), ls in zip(choices, ('-', (0, (6, 3)), (0, (1.2, 2.2)))):
    fg, fa = sols[lab]
    axb.plot([Nf[i] for i in ib], [float(mp.re(fg[i])) for i in ib], color=BLUE, lw=1.8, ls=ls, label='(2) GMPW, ' + tex)
    idx = [i for i in ib if abs(Ns_a[i]/2 - int(Ns_a[i]/2)) < 1e-9 and Ns_a[i] >= 2]
    axb.plot([Nf[i] for i in idx], [float(mp.re(fa[i])) for i in idx], ls='none', marker='o', ms=6.5, mfc=AQUA,
             mec='white', mew=1.4)
    yend = float(mp.re(fg[ib[-1]]))
    slope = {'zero bare counterterm': '+2/3', 'no induced mass': '0', 'opposite sign': '−2/3'}[lab]
    axb.annotate(f'slope {slope}', xy=(Nb_max, yend), xytext=(Nb_max + 0.4, yend), va='center', color=INK2,
                 fontsize=10.5)
axb.plot([], [], ls='none', marker='o', ms=6.5, mfc=AQUA, mec='white', mew=1.4, label='(3) audit, corresponding $c_3$')
axb.set_xlim(0, Nb_max + 6)
axb.set_ylim(-45, 20)
axb.set_xlabel('number of e-folds  N = ln a')
axb.set_ylabel(r'Re$[\tilde u_1/\tilde u_0]$   in units $\kappa^2H^2/(4\pi)^2 = GH^2/\pi$')
axb.set_title('(b) GMPW (115) and the audit: same mode function', loc='left', fontsize=12.5)
axb.legend(loc='upper left', fontsize=10, handlelength=2.6)
fig.text(0.01, 0.006, 'Rescaled frame, corrected operator $\\partial_t^2+H\\partial_t$; '
         '$a\\,u_{\\rm CC}\\sqrt{2k}\\,e^{ik\\eta} = 1+\\tilde u_1/\\tilde u_0$.  (1): late-time forms '
         '(C (54)), $\\Delta c_3=\\Delta c_4=0$.\n(2), (3): exact in $k$, $k=Ha(\\eta_i)$, data at $a_0=1.25$, memory from $a=1$, '
         '$\\gamma_{\\rm fin}=0$, $\\mu=H/2$, audit $H^2\\nabla^2$ constant matched (these set only the offset).',
         fontsize=9.5, color=INK2, linespacing=1.5)
fig.tight_layout(rect=(0, 0.07, 1, 1))
png = os.path.join(HERE, 'mode_evolution.png')
pdf = os.path.join(HERE, 'mode_evolution.pdf')
fig.savefig(png, dpi=200, facecolor='white')
fig.savefig(pdf, facecolor='white')
print('   wrote mode_evolution.png and mode_evolution.pdf')
sys.stdout.flush()
print(f'[runtime {time.time() - t_start:.0f} s]', file=sys.stderr)
