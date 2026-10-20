"""corrected_inputs.py -- T26 (sequential pass): the CORRECTED inputs of Table X (corrected outputs of earlier tasks).

Data only, with the ledger source of every item.  printed_inputs.py keeps the printed inputs (first draft).

  RAW_R2, RAW_R3   corrected Totals of Tables XXI-XXXI (T22 corrected output (2) and (1)): representation R2 (T20/T21 derived
                   rows, the primary one for localization) and R3 (the unique {gamma1, gamma2, eps2} representation of the
                   same kernel).  Exact in D.  Transcribed from code/T25/corrected_inputs.py, which is a machine transcription
                   of code/T22/expected_output/derived.txt; check_07_dropped_log_exactD.py re-derives every entry with the
                   T22 engine (copied here as t22_*.py) and checks the transcription.
                   Format (T22):  f_X = U [cDp1 (1/y)^(D+1) + cD (1/y)^D + cDm1 (1/y)^(D-1) + cDm2 (1/y)^(D-2) + a3 (1/y)^(D-3)]
                                        + U (G1/g) [h0 y^(-D/2) + b1 y^(1-D/2)] + (more regular terms),
                   U = H^(2D-4) pi^-D Gamma(D/2-1)^2,  G1/g = Gamma(D+1)/(Gamma(D/2+1) Gamma(D/2-1) 4^(D/2)) -> 3/4.
                   D = 4 slot of 1/y: [c4 + l4 ln(y/4)]/y in units H^4/pi^4 (c4 = a3(4) + (3/4) b1(4)).
  DROPPED_LOGS_R2  NEW in T26 (ledger T26-2): the complete D = 4 coefficient functions of R2 contain one y^0 logarithm that the
                   Totals format drops: f_zeta > -(1/24) (H^4/pi^4) ln y (rows_D4.py, check_06; exact-D check in check_07).
                   R3 has none (its f_X are rational at D = 4).
  TABLE_II_CORR    corrected Table II (T19-2/T19-4): only (aa')(a^2+a'^2) H^2 Lap x 16/x, unit kappa kappa~ H^4/(4pi)^4
                   (no localization; Lap of the propagator power with a finite coefficient).
  CN_CORR          sign: -iM~^2_3pt,cross|normal = + kappa kappa~ sum_X X f_X  (T20-1).
  WEIGHT_KK        kappa kappa~ / kappa^2 = (D-2)/(8(D-1)) -> 1/12 (T18-1); printed prefactor kappa~^2.
  N0_CORR          (1/y)^D localized with the corrected nonlocal part of (147) (T09-2): N_0 = Bx N_1/24 ('recomposed').

Units of the assembled Table X: coefficients of kappa kappa~ H^4/(4pi)^4 (the printed header has kappa~^2; per prefactor the
numbers are the same objects, T18-1).  Run `python3 corrected_inputs.py` to print the D = 4 data (< 1 s).
"""
import sympy as sp
from printed_inputs import D, x

R = sp.Rational


def S(s):
    return sp.sympify(s, locals={'D': D})


SOURCE = ("T22 corrected outputs (1)-(2) (code/T22/expected_output/derived.txt, sections 'SEQUENTIAL PASS, R2/R3'), "
          "as transcribed in code/T25/corrected_inputs.py")

_KEYS = ('cDp1', 'cD', 'cDm1', 'cDm2', 'a3', 'b1', 'h0', 'c4', 'l4')


def _row(*vals):
    return {k: S(v) for k, v in zip(_KEYS, vals)}


RAW_R2 = {
    'alpha':  _row('0', '0', '0', '0', '0', '0', '0', '0', '0'),
    'beta1':  _row('0', '0', '0', '(D - 6)*(D - 1)/4', '(D - 1)*(D**3 - 14*D**2 + 68*D - 104)/(32*(D - 3))',
                   '2/(D - 2)', '0', '3/2', '0'),
    'beta2':  _row('0', '0', '-(D - 2)**2/8', '-D*(D - 2)*(D - 1)/64', '-D*(D - 2)**2*(D - 1)*(D + 2)/(1024*(D - 3))',
                   '(D - 1)/(2*D)', '0', '0', '0'),
    'gamma1': _row('D*(D - 2)**2*(D + 1)', '(D - 2)**2*(D**3 - 14*D**2 + 11*D + 8)/8',
                   '(D - 2)**2*(D**4 - 27*D**3 + 110*D**2 + 188*D - 424)/128',
                   '(D**7 - 42*D**6 + 371*D**5 - 20*D**4 - 13788*D**3 + 70976*D**2 - 132000*D + 75264)/3072',
                   '(D**9 - 54*D**8 + 601*D**7 + 928*D**6 - 66392*D**5 + 614464*D**4 - 2828784*D**3 + 6995584*D**2'
                   ' - 8557056*D + 3833856)/(98304*(D - 3))',
                   '-(5*D**6 + 7*D**5 - 79*D**4 + 215*D**3 - 388*D**2 - 132*D + 432)/(2*D*(D - 2)*(D - 1)*(D + 2)*(D + 4))',
                   '-(D - 2)*(D**3 + 2*D**2 - 9*D - 6)/(D*(D - 1)*(D + 2))', '-3', '0'),
    'gamma2': _row('-D*(D - 2)**2*(D + 1)/2', '-(D - 2)**3*(D**2 - 10*D - 5)/16',
                   '-(D - 2)**2*(D**4 - 23*D**3 + 86*D**2 - 72*D - 64)/256',
                   '-(D - 2)*(D**6 - 34*D**5 + 207*D**4 + 28*D**3 - 4228*D**2 + 11328*D - 6912)/6144',
                   '-(D - 2)**2*(D**7 - 42*D**6 + 245*D**5 + 1636*D**4 - 27204*D**3 + 115856*D**2 - 195456*D + 110592)'
                   '/(196608*(D - 3))',
                   '-(D**5 + 3*D**4 - 4*D**3 + 68*D**2 - 176*D - 64)/(8*D*(D + 2)*(D + 4))',
                   '(D - 2)*(D**3 + 2*D**2 - 9*D - 6)/(2*D*(D - 1)*(D + 2))', '0', '0'),
    'gamma3': _row('0', '0', '-(D - 2)**2*(D - 1)/4', '-D*(D - 2)**2*(D - 1)/32', '-D*(D - 2)**2*(D - 1)*(D + 2)/512',
                   '(D - 2)*(D - 1)/(2*D)', '0', '0', '0'),
    'delta':  _row('0', '0', '0', '(D - 2)/(16*(D - 1))', '(D - 4)*(D - 2)**2/(128*(D - 3)*(D - 1))', '0', '0', '0', '0'),
    'eps1':   _row('0', '0', '-(D - 3)*(D - 2)**2/(8*(D - 1))', '-(D - 2)*(D**3 - 14*D**2 + 49*D - 62)/(64*(D - 1))',
                   '-(D - 2)*(D**5 - 24*D**4 + 149*D**3 - 574*D**2 + 952*D - 576)/(1024*(D - 3)*(D - 1))',
                   '-2/D', '0', '5/8', '0'),
    'eps2':   _row('0', '0', '(D - 2)**2/(8*(D - 1))', '-(4*D**3 - 17*D**2 + 8*D + 12)/(32*(D - 1))',
                   '-(D - 2)*(17*D**4 - 187*D**3 + 582*D**2 - 400*D - 128)/(1024*(D - 3)*(D - 1))',
                   '-2/(D*(D - 2))', '0', '-1/6', '0'),
    'eps3':   _row('0', '0', '0', '-(D - 6)*(D - 2)**2/(64*(D - 1))', '-D*(D - 2)**2*(D + 4)/(512*(D - 1))', '0', '0',
                   '-1/12', '0'),
    'zeta':   _row('0', '0', '0', '0', '-(D - 2)/(32*(D - 3))', '0', '0', '-1/16', '0'),
}

_ZERO = _row('0', '0', '0', '0', '0', '0', '0', '0', '0')
RAW_R3 = {X: dict(_ZERO) for X in RAW_R2}
RAW_R3['gamma1'] = _row('0', '-D*(D - 2)**2*(D - 1)/2', '-(D - 2)**2*(D - 1)*(D**2 - 8*D + 24)/16',
                        '-(D - 2)*(D - 1)*(D**4 - 16*D**3 + 140*D**2 - 544*D + 768)/256',
                        '-(D - 2)**2*(D - 1)*(D**4 - 18*D**3 + 224*D**2 - 1200*D + 2304)/6144',
                        '(D**2 - 4*D + 12)/(D*(D + 2))', 'D - 2', '0', '0')
RAW_R3['gamma2'] = _row('0', '0', 'D*(D - 4)*(D - 2)**2/32', '(D - 6)*(D - 2)*(D - 1)*(D**2 - 20*D + 48)/256',
                        '(D - 8)*(D - 2)**2*(D - 1)*(D**3 - 38*D**2 + 192*D - 288)/(4096*(D - 3))',
                        '-(D - 2)/2', '-(D - 2)/2', '0', '0')
RAW_R3['eps2'] = _row('0', '0', '0', '-(D - 4)*(11*D**2 - 26*D + 16)/(64*(D - 1))',
                      '-(D - 6)*(D - 2)*(11*D**2 - 52*D + 48)/(512*(D - 3))', '-1/(D - 2)', '0', '-1/4', '0')

DROPPED_LOGS_R2 = {'zeta': R(-1, 24)}          # coefficient of (H^4/pi^4) ln y in f_X at D = 4 (T26-2)
DROPPED_LOGS_R3 = {}

TABLE_II_CORR = {('p1s', 0, 1): 16/x}           # T19 corrected output (3), unit kappa kappa~ H^4/(4pi)^4
CN_CORR = 1                                      # T20-1
WEIGHT_KK = (D - 2)/(8*(D - 1))                  # T18-1: kappa kappa~/kappa^2
N0_CORR = 'recomposed'                           # T09-2: (1/y)^D -> Bx (1/y)^(D-1)/(2D(D-1)), nonlocal part Bx N_1/24
G1G_4 = R(3, 4)                                  # G1/g at D = 4


def at4(c):
    v = sp.sympify(c)
    if not v.has(D):
        return v
    v4 = sp.simplify(v.subs(D, 4))
    if v4.has(sp.zoo, sp.oo, sp.nan):
        raise ValueError('pole at D = 4: %s' % c)
    return v4


def totals_format(raw, logs=None):
    """Convert T22-format data into the derived.py Totals format:
    c_p1, c0, c1, c2 (exact D, unit PREF = U), h0 (exact D, unit U G1/g; kept as a function, no localization),
    e, t (D = 4 coefficients of (H^4/pi^4)/y and (H^4/pi^4) ln(y)/y), logy0 (D = 4 coefficient of (H^4/pi^4) ln y).
    Checks the slot identity c4 = a3(4) + (3/4) b1(4)."""
    out = {}
    for X, r in raw.items():
        chk = sp.simplify(at4(r['a3']) + G1G_4*at4(r['b1']) - r['c4'])
        if chk != 0:
            raise ValueError('slot identity fails for %s: %s' % (X, chk))
        out[X] = dict(cp1=r['cDp1'], c0=r['cD'], c1=r['cDm1'], c2=r['cDm2'], h0=r['h0'],
                      e=sp.nsimplify(r['c4'] - 2*sp.log(2)*r['l4']), t=r['l4'], logy0=(logs or {}).get(X, 0),
                      src='T22 corrected Totals (%s)' % ('R2' if raw is RAW_R2 else 'R3'))
    return out


TOTALS_R2 = totals_format(RAW_R2, DROPPED_LOGS_R2)
TOTALS_R2_NOLOG = totals_format(RAW_R2, {})
TOTALS_R3 = totals_format(RAW_R3, DROPPED_LOGS_R3)


if __name__ == '__main__':
    print('== T26 corrected inputs (sequential pass) ==')
    print('source of the Totals:', SOURCE)
    for name, tt in (('R2', TOTALS_R2), ('R3', TOTALS_R3)):
        print('-- %s at D = 4 (units H^4/pi^4; h0 in units of (3/4) H^4/pi^4 y^-2 after G1/g -> 3/4) --' % name)
        for X, t in tt.items():
            vals = {k: at4(t[k]) for k in ('cp1', 'c0', 'c1', 'c2', 'h0')}
            vals.update(e=t['e'], t=t['t'], logy0=t['logy0'])
            nz = {k: v for k, v in vals.items() if v != 0}
            print('  %-7s %s' % (X, nz if nz else 0))
    print('dropped y^0 logarithms (R2):', DROPPED_LOGS_R2, ' (R3):', DROPPED_LOGS_R3)
    print('corrected Table II:', TABLE_II_CORR, '; sign cN =', CN_CORR, '; weight kappa kappa~/kappa^2 =', WEIGHT_KK,
          '->', WEIGHT_KK.subs(D, 4))
