"""The audit's corrected nonlocal kernel at x != x' (D = 4, rescaled frame, conformal coordinates).

Source: task T27, corrected output (5) (notes chapter T27, Eq. "T27:closed"; ledger outputs.T27), produced by
code/T27/check_10_nonlocal_total.py during the audit:

    -iM~^2|_{x != x'} = -(2 kappa^2/pi^4) [ H^2/Dx^6 + 1/(a a' Dx^8) + (15/4) H^2 Deta^2/Dx^8 ],

with 1/(a a') = H^2 eta eta', Deta = eta - eta', Dx^2 = |x - x'|^2 - Deta^2 (Feynman i eps understood).
Sector shares (T24, T26, T27):
    kinetic x kinetic      : -(kappa^2 H^2/(4 pi)^4) [ 384/Dx^6 + 1920 Deta^2/Dx^8 ]
    kinetic x conformal    : -(kappa^2/(2 pi^4)) [ H^2/Dx^6 + 4/(a a' Dx^8) ]   (cross weight kappa kappa~ = kappa^2/12)
    conformal x conformal  : 0   (S5: the CC-CC 3-point kernel vanishes at D = 4 for x != x')
Canonical form (T24 convention): (kappa^2 H^8/(4 pi)^4) a a' [p^2 Phi_pp + p s Phi_ps + s^2 Phi_ss],
p = a a', s = a^2 + a'^2, y = a a' H^2 Dx^2.

The functions below accept sympy or mpmath arguments (pass pi = sympy.pi or mpmath.pi).
"""
import os

import sympy as sp

y_sym = sp.Symbol('y')


def total(kappa, H, eta, etap, s, pi):
    """Corrected total nonlocal kernel -iM~^2 at x != x'; s = Dx^2."""
    deta = eta - etap
    inv_aap = H**2 * eta * etap
    return -2 * kappa**2 / pi**4 * (H**2 / s**3 + inv_aap / s**4 + 15 * H**2 * deta**2 / (4 * s**4))


def kinetic(kappa, H, eta, etap, s, pi):
    """Kinetic x kinetic share (T24)."""
    deta = eta - etap
    return -kappa**2 * H**2 * (384 / s**3 + 1920 * deta**2 / s**4) / (256 * pi**4)


def cross(kappa, H, eta, etap, s, pi):
    """Kinetic x conformal share, both orderings, kappa^2 units (T26 with weight 1/12)."""
    inv_aap = H**2 * eta * etap
    return -kappa**2 / (2 * pi**4) * (H**2 / s**3 + 4 * inv_aap / s**4)


def cccc(kappa, H, eta, etap, s, pi):
    """Conformal x conformal share (S5): zero at x != x'."""
    return 0 * kappa


SECTOR = {'kinetic': kinetic, 'cross': cross, 'cccc': cccc}

# Canonical forms (units kappa^2 H^8/(4 pi)^4, times a a'), as stored by code/T27/check_10_nonlocal_total.py
y = y_sym
CANON_TOTAL = (3328 / y**4 - 512 / y**3, -1920 / y**4, sp.Integer(0))
CANON_KINETIC = (-384 * (y - 10) / y**4, -1920 / y**4, sp.Integer(0))
CANON_CROSS_PER_KKT = (-1536 * (y + 4) / y**4, sp.Integer(0), sp.Integer(0))   # per kappa kappa~
CANON_CROSS = tuple(sp.Rational(1, 12) * c for c in CANON_CROSS_PER_KKT)   # kappa^2 units


def check_stored_T27():
    """Read-only check that this module transcribes the stored output of code/T27/check_10_nonlocal_total.py.

    Returns (found, ok, messages). found = False if the T27 output file is not present (e.g. the folder is used
    outside the repository); then nothing is asserted.
    """
    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(here, '..', '..', 'T27', 'expected_output', 'check_10_nonlocal_total.txt')
    if not os.path.exists(path):
        return False, True, ['code/T27/expected_output/check_10_nonlocal_total.txt not found; skipped']
    with open(path, encoding='utf-8') as fh:
        text = fh.read()
    msgs, ok = [], True
    Y = sp.Symbol('Y')

    def parse_line(prefix):
        for line in text.splitlines():
            if line.strip().startswith(prefix):
                part = line.split(':', 1)[1]
                vals = []
                for piece in part.split(';'):
                    if '=' in piece:
                        vals.append(sp.sympify(piece.split('=', 1)[1].strip(), locals={'Y': Y}).subs(Y, y))
                return tuple(vals)
        return None

    kin = parse_line('(1) direct kinetic kernel')
    crs = parse_line('(2) direct cross kernel')
    good_k = kin is not None and all(sp.simplify(a - b) == 0 for a, b in zip(kin, CANON_KINETIC))
    good_c = crs is not None and all(sp.simplify(a - b) == 0 for a, b in zip(crs, CANON_CROSS_PER_KKT))
    good_t = '(Phi_pp, Phi_ps, Phi_ss) = (3328/y^4 - 512/y^3, -1920/y^4, 0): True' in text
    good_x = "= -(kappa^2/(4pi)^4)[512 H^2/Dx^6 + 512/(aa' Dx^8) + 1920 H^2 Deta^2/Dx^8]: True" in text
    for name, good in (('kinetic canonical form', good_k), ('cross canonical form (per kappa kappa~)', good_c),
                       ('total canonical form', good_t), ('total closed form in Dx', good_x)):
        msgs.append('T27 stored output, %-40s transcribed correctly: %s' % (name, good))
        ok = ok and good
    return True, ok, msgs
