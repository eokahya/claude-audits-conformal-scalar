"""corrected_inputs.py -- T24 (sequential pass): the CORRECTED inputs of the Table VI assembly, i.e. our
corrected results of the earlier tasks wherever they differ from the printed inputs of Paper B
(arXiv:1704.05880v3).

Contents
  TOTALS_CORR   corrected Totals of Tables XI-XX (T17 corrected outputs (1); ledger T16-10..T16-12,
                T17-1..T17-5):  f_X = Nfac(D)[c1 (1/y)^(D-1) + c2 (1/y)^(D-2)] + (H^4/pi^4)[c + l ln(y/4)]/y
                at D = 4, Nfac = H^(2D-4) pi^-D Gamma(D/2-1)^2.  No (1/y)^D term in any f_X (so the
                corrected (147) of T09-2 is not needed).  The exact-D 1/y slot a(D) y^(3-D) + b(D) y^(1-D/2)
                has no pole and, in the paper's bookkeeping (L) (T23 corrected output (2)), stays nonlocal
                under the external operators: only its D = 4 limit (c + l ln(y/4))/y enters Table VI.
                Representation: the T16 derived rows (reading R; beta1 folded into gamma1 pointwise).
  TABLE_I_CORR  corrected Table I (T15 corrected output (4); ledger T15-4): coefficients of
                kappa^2 H^4/(4 pi)^4, x = y/4; no ln(aa') entries.
  S_N_CORR      +1:  -iM~^2_3ptK|normal = +kappa^2 sum_X X[f_X]  (T16-6: (103) prints -kappa^2, a typo).
  OPERATORS     (90)-(100) as printed (confirmed by T05/T16), identical to printed_inputs.OPERATORS.

The values are transcribed from the T17 / T15 corrected outputs (code/T17/expected_output/derived.txt,
code/T15/expected_output/derived.txt); check_transcription() re-reads those stored outputs and compares.
Running this file prints the inputs and the transcription check.  Runtime < 1 s.
"""
import os
import re
import sympy as sp
import printed_inputs as P

R = sp.Rational
D, x, lnaa = P.D, P.x, P.lnaa
lx = sp.log(x)

# ---------------------------------------------------------------- corrected Totals (T17)
TOTALS_CORR = {
    'alpha':  dict(c1=sp.Integer(0), c2=-D/(64*(D - 1)), c=R(-3, 16), l=R(-3, 32),
                   src="T17 (1); printed c1, c2 confirmed; finite part T17-5"),
    'beta2':  dict(c1=D*(D - 2)**2/(64*(D - 1)),
                   c2=(D - 2)*(D**3 - 6*D**2 - 4*D + 12)/(512*(D - 1)), c=R(-3, 64), l=R(0),
                   src="T17 (1); c2: T17-1; finite part T17-5"),
    'gamma1': dict(c1=D*(D - 2)**3*(3*D - 2)/(128*(D - 1)),
                   c2=(D - 2)**2*(3*D**4 - 43*D**3 + 48*D**2 + 20*D - 24)/(1024*(D - 1)), c=R(9, 32), l=R(3, 8),
                   src="T17 (1); T17-2; finite part T17-5"),
    'gamma2': dict(c1=-D*(D - 2)**2/64,
                   c2=-(D - 2)**2*(D**3 - 6*D**2 - 4*D + 12)/(512*(D - 1)), c=R(3, 64), l=R(0),
                   src="T17 (1); c1 inherited T16-10; c2 T17-3; finite part T17-5"),
    'gamma3': dict(c1=D*(D - 2)**2/64, c2=sp.Integer(0), c=R(3, 64), l=R(0),
                   src="T17 (1); c1 inherited T16-10; c2 T17-3; finite part T17-5"),
    'delta':  dict(c1=sp.Integer(0), c2=D/(128*(D - 1)), c=R(25, 192), l=R(1, 16),
                   src="T17 (1); printed c1, c2 confirmed; finite part T17-5"),
    'eps1':   dict(c1=-D*(D - 2)**2/(32*(D - 1)),
                   c2=-(D - 2)*(D**3 - D**2 - 14*D + 16)/(256*(D - 1)), c=R(11, 192), l=R(0),
                   src="T17 (1); printed c1 confirmed; c2 T17-3; finite part T17-5"),
    'eps2':   dict(c1=sp.Integer(0), c2=-(D - 2)**2*(5*D - 2)/(256*(D - 1)), c=R(-61, 192), l=R(-1, 8),
                   src="T17 (1); c2 inherited T16-10/T16-12; finite part T17-5"),
    'eps3':   dict(c1=sp.Integer(0), c2=(D - 2)**2*(2*D - 1)/(128*(D - 1)), c=R(5, 192), l=R(0),
                   src="T17 (1); T17-4 (printed (1/y)^(D-1) term spurious)"),
    'zeta':   dict(c1=sp.Integer(0), c2=sp.Integer(0), c=R(-1, 96), l=R(0),
                   src="T17 (1); finite constant T17-5 (printed -1/48 wrong pointwise)"),
}

# ---------------------------------------------------------------- corrected Table I (T15)
TABLE_I_CORR = {
    ('aa2', 0, 1): 4/x,          # (aa')^2 H^2 Lap   : 4/x        (printed 12 ln x - 10/x + ln(aa')[9 ln x + 20/x])
    ('aa1', 0, 2): -8*lx,        # (aa') Lap^2        : -8 ln x    (printed -ln x + ln(aa')[2 ln x - 2/x])
}                                # (aa')^3 H^4 and (aa')(a^2+a'^2) H^2 Lap: 0 (printed -48/x - 30 ln(aa')/x, -6/x + 12 ln(aa')/x)

S_N_CORR = +1
OPERATORS = P.OPERATORS


def totals_for_assemble(totals=None):
    """Convert TOTALS_CORR to the format of derived.assemble(): e = c, finite = l ln(Y/4)/Y."""
    Y = sp.Symbol('y', positive=True)
    totals = totals or TOTALS_CORR
    out = {}
    for k, v in totals.items():
        out[k] = dict(c1=v['c1'], c2=v['c2'], e=v['c'], finite=v['l']*sp.log(Y/4)/Y)
    return out


def check_transcription():
    """Compare TOTALS_CORR with the stored T17 corrected output and TABLE_I_CORR with the stored T15 output."""
    here = os.path.dirname(os.path.abspath(__file__))
    ok = True
    p17 = os.path.join(here, '..', 'T17', 'expected_output', 'derived.txt')
    if os.path.exists(p17):
        txt = open(p17).read().split('\n\n')[0]
        for line in txt.splitlines()[1:]:
            m = re.match(r'Table\s+\S+\s+f_(\w+)\s+\(1/y\)\^D: (.*?) \| \(1/y\)\^\{D-1\}: (.*?) \| '
                         r'\(1/y\)\^\{D-2\}: (.*?) \| 1/y pole: (.*?) \| D=4: \[(.*?) \+ \((.*?)\) ln\(y/4\)\]/y', line)
            if not m:
                continue
            X = m.group(1)
            vals = [sp.sympify(m.group(i), locals={'D': D}) for i in (2, 3, 4, 6, 7)]
            t = TOTALS_CORR[X]
            same = (vals[0] == 0 and sp.simplify(vals[1] - t['c1']) == 0 and sp.simplify(vals[2] - t['c2']) == 0
                    and vals[3] == t['c'] and vals[4] == t['l'])
            ok &= same
            print(f"  T17 stored corrected Total f_{X:6s}: transcription agrees: {same}")
    else:
        print("  (T17 stored output not found; transcription not checked)")
        ok = False
    p15 = os.path.join(here, '..', 'T15', 'expected_output', 'derived.txt')
    if os.path.exists(p15):
        line = [ln for ln in open(p15).read().splitlines() if 'TableI_corrected' in ln][-1]
        same = ('"(aa\')^3 H^4": 0' in line and '"(aa\')^2 H^2 Lap": 4/x' in line
                and '"(aa\')(a^2+a\'^2) H^2 Lap": 0' in line and '"(aa\') Lap^2": -8*log(x)' in line)
        ok &= same
        print(f"  T15 stored corrected Table I: transcription agrees: {same}")
    else:
        print("  (T15 stored output not found; transcription not checked)")
        ok = False
    return ok


if __name__ == '__main__':
    print("Corrected inputs of T24 (sequential pass)")
    print("\nCorrected Totals (T17): f_X = Nfac[c1 y^(1-D) + c2 y^(2-D)] + (H^4/pi^4)[c + l ln(y/4)]/y at D=4")
    for k, v in TOTALS_CORR.items():
        print(f"  {k:7s} c1 = {sp.factor(v['c1'])};  c2 = {sp.factor(v['c2'])};  c = {v['c']};  l = {v['l']}   [{v['src']}]")
        print(f"          at D=4: c1 = {sp.nsimplify(v['c1'].subs(D, 4))}, c2 = {sp.nsimplify(v['c2'].subs(D, 4))}")
    print("\nCorrected Table I (T15), coefficient of kappa^2 H^4/(4pi)^4:")
    for k, v in TABLE_I_CORR.items():
        print(f"  {P.row_name(k):32s}: {v}")
    print(f"\ns_N = {S_N_CORR}  (T16-6)")
    print("\nTranscription check against the stored upstream outputs:")
    print("  ALL TRANSCRIPTIONS AGREE:", check_transcription())
