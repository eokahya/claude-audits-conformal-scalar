"""variants_inputs.py -- T26: corrected-variant inputs owned by OTHER tasks, copied here as data.

They are used only for the variant tables (propagation previews); the T26 verdicts use the printed inputs.

  TOTALS_T22       Totals of Tables XXI-XXXI recomputed by task T22 from the printed rows (default readings),
                   copied from code/T22/expected_output/derived.txt (file dated 2026-10-19 02:06).  Same format as
                   printed_inputs.TOTALS: c0, c1, c2 exact in D (units PREF), e and t = D = 4 coefficients of
                   (H^4/pi^4)/y and (H^4/pi^4) ln(y)/y.  NOTE: T22 finds a (1/y)^D term in f_gamma3, a (1/y)^(D-1)
                   term in f_eps1 and ln(y)/y terms; if T22 revises its values, rerun derived.assemble with them.
  TABLE_II_T19     Table II recomputed by task T19 (code/T19/README.md, 2026-10-19 01:26): the correct log part
                   is (aa')(a^2+a'^2)H^2 Lap * 16/x only.
  TABLE_II_Y       Table II obtained from the PRINTED (112) with the paper's own y-calculus ((84): I[f] = Int dy);
                   derived in check_05_diagnosis.py (section A) and stored here for derived.py.
  TOTALS_GAMMA2_304  the printed Totals with the constant of the Table XXV (1/y)^(D-2) coefficient read as +304
                   instead of the printed -304 (the reading under which T25 finds the paper's own Table VII gamma2
                   entry, Table VII Total and (162) consistent; owner T22).
Data module (no output); runtime negligible.
"""
import sympy as sp
from printed_inputs import D, x, TOTALS

R = sp.Rational
ln2 = sp.log(2)

TOTALS_T22 = {
    'alpha':  dict(c0=0, c1=0, c2=0, e=R(-1, 8), t=0, src='T22 derived.txt'),
    'beta1':  dict(c0=0, c1=0, c2=-(D - 1)/2, e=R(-3, 4), t=0, src='T22 derived.txt'),
    'beta2':  dict(c0=0, c1=-(D - 2)**2/8, c2=-D*(D - 2)*(D - 1)/64, e=R(5, 8) - R(3, 2)*ln2, t=R(3, 4),
                   src='T22 derived.txt'),
    'gamma1': dict(c0=0, c1=-(D - 2)**2*(3*D + 2)/8, c2=-(D - 2)*(12*D**3 - 69*D**2 - 166*D + 364)/64,
                   e=R(103, 8) - R(15, 2)*ln2, t=R(15, 4), src='T22 derived.txt'),
    'gamma2': dict(c0=0, c1=D*(D - 2)**2*(D + 6)/32,
                   c2=(D**5 - 5*D**4 + 12*D**3 - 226*D**2 + 748*D - 624)/256,
                   e=R(3, 4) + 3*ln2, t=R(-3, 2), src='T22 derived.txt'),
    'gamma3': dict(c0=-D*(D - 2)**2*(D - 1)/8, c1=-(D - 2)**2*(D**3 - 5*D**2 - 14*D + 28)/64,
                   c2=-(D - 2)**2*(D**4 - 7*D**3 - 114*D**2 + 512*D - 576)/1024,
                   e=R(-39, 16) + R(9, 2)*ln2, t=R(-9, 4), src='T22 derived.txt'),
    'delta':  dict(c0=0, c1=0, c2=0, e=R(-1, 16), t=0, src='T22 derived.txt'),
    'eps1':   dict(c0=0, c1=-(D - 2)**2*(2*D**2 - 6*D + 5)/(8*(D - 3)*(D - 1)),
                   c2=-(D - 2)*(2*D**4 - 2*D**3 + 3*D**2 - 70*D + 172)/(64*(D - 3)*(D - 1)),
                   e=R(-97, 16) + 3*ln2, t=R(-3, 2), src='T22 derived.txt'),
    'eps2':   dict(c0=0, c1=0, c2=-(D**3 - 46*D**2 + 108*D - 56)/(64*(D - 1)), e=0, t=0, src='T22 derived.txt'),
    'eps3':   dict(c0=0, c1=0, c2=-(D - 2)**2*(D**2 - 4*D + 10)/(32*(D - 3)*(D - 1)), e=R(-1, 8), t=0,
                   src='T22 derived.txt'),
    'zeta':   dict(c0=0, c1=0, c2=0, e=R(1, 4), t=0, src='T22 derived.txt'),
}

TABLE_II_T19 = {('p1s', 0, 1): 16/x}

TABLE_II_Y = {('p3', 0, 0): 144/x, ('p2s', 0, 0): -48/x, ('p2', 0, 1): -96*sp.log(x), ('p1s', 0, 1): -8/x}

TOTALS_GAMMA2_304 = {k: dict(v) for k, v in TOTALS.items()}
TOTALS_GAMMA2_304['gamma2']['c2'] = (D - 2)*(D**4 - 3*D**3 + 4*D**2 - 212*D + 304)/256
TOTALS_GAMMA2_304['gamma2']['src'] = 'Table XXV with +304 (T25 hint), not printed'
