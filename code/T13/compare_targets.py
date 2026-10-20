"""compare_targets.py -- derived T13 targets (derived.assemble) versus the printed Paper B targets.

Purpose
    One table that lines up, target by target, the values recomputed by derived.assemble()
    from the printed inputs with the printed values of Paper B (arXiv:1704.05880v3) as
    transcribed in printed_targets.py: (17) coefficients, (49)-(51), (52) A coefficients and
    D = 4 finite parts, (53) brackets, (54) second line, (57) bracket coefficients
    (pole residues and finite ln(aa') coefficients).  Also re-runs assemble() with the
    printed (17) third coefficient (-1/4 in place of the (14) value -1/2) to show what that
    reading would imply.

Method
    SymPy; no new physics (the derivations are in derived.py and the check_* scripts).

Expected result
    agreement for (17) signs and coefficients 1, 2, 4; (49)-(51); (52) lines 1, 2, 4;
    disagreement for the (17) third coefficient, (52) line 3 (tensor and finite part),
    (53) brackets, (54) line 2, and every coefficient of (57).

Runtime
    about 7 s.
"""
import sympy as sp
import derived as DV
from printed_inputs import INPUTS, D, Pc
from printed_targets import TARGETS

res = DV.assemble()
P = TARGETS
yes = lambda c: 'agree' if c else 'DIFFER'

print("== (17) coefficients of the four structures (units kappa^2) ==")
for n_, (dv, pv) in enumerate(zip(res['eq17'], P['eq17_coeffs']), 1):
    print(f"  term {n_}: derived {dv!s:8s} printed {pv!s:8s} [{yes(sp.simplify(dv - pv) == 0)}]")

print("== (49)-(51) (units of k) ==")
cl = res['eq49_51']
print(f"  (49): derived {cl['Lambda_over_k']}  printed -Pc + 2 ln a  [{yes(sp.simplify(cl['Lambda_over_k'] - (-Pc + 2*sp.Symbol('lna'))) == 0)}]")
print(f"  (50): derived {cl['b_over_k']}  printed {P['eq50_over_k']}  [{yes(sp.simplify(cl['b_over_k'] - P['eq50_over_k']) == 0)}]")
print(f"  (51): derived {cl['c_over_k']}  printed {P['eq51_over_k']}  [{yes(sp.simplify(cl['c_over_k'] - P['eq51_over_k']) == 0)}]")

print("== (52): A coefficients (exact D) and D = 4 finite parts (units h = H^2/16pi^2) ==")
s = res['eq52_split']
p = P['eq52']
rows = [('X1', s['X1']['A'], p['X1']['A'], s['X1']['F_D4_over_h'], p['X1']['fin'] / sp.Symbol('h')),
        ('X2', s['X2']['A'], p['X2']['A'], s['X2']['F_D4_over_h'], p['X2']['fin'] / sp.Symbol('h')),
        ('X3 etabar^{rs}', s['X3']['bar']['A'], p['X3']['A'], s['X3']['bar']['F_D4_over_h'], p['X3']['fin_etabar'] / sp.Symbol('h')),
        ('X3 d^r_0 d^s_0', s['X3']['d0d0']['A'], 0, s['X3']['d0d0']['F_D4_over_h'], p['X3']['fin_d0d0'] / sp.Symbol('h')),
        ('X4 deltabar^s_a', s['X4']['bar']['A'], p['X4']['A'], s['X4']['bar']['F_D4_over_h'], p['X4']['fin_deltabar']),
        ('X4 d^0_a d^s_0', s['X4']['d0d0']['A'], 0, s['X4']['d0d0']['F_D4_over_h'], p['X4']['fin_d0d0'] / sp.Symbol('h'))]
for name, Ad, Ap, Fd, Fp in rows:
    print(f"  {name:16s}: A derived {sp.factor(Ad)!s:28s} printed {sp.factor(Ap)!s:28s} [{yes(sp.simplify(Ad - Ap) == 0)}]"
          f" ; finite derived {Fd} printed {sp.simplify(Fp)} [{yes(sp.simplify(Fd - Fp) == 0)}]")
print("  (X3: the printed A part carries no tensor; the derived one is -4/(D-3) etabar^{rs})")

print("== (53): brackets ==")
e53 = res['eq53']
print(f"  derived: -i k^2 [{sp.factor(sp.I*e53['coef_dmu_Lambda_dmu'])}] d^mu(Lambda d_mu delta) "
      f"+ i k^2 [{sp.factor(-sp.I*e53['coef_Lambda_lap'])}] Lambda lap delta")
print(f"           + B/C: [{e53['BC_d0d0']}] d_0^2 delta + [{e53['BC_lap']}] lap delta (times kappa^2)")
print(f"  printed: [{P['eq53']['pole_bracket']}] d^mu(Lambda d_mu delta)-type in both lines, no separate lap term; "
      f"extra finite (1/4) d_0^2")
print(f"  bracket of d^mu(Lambda d_mu): derived D(D-1)/4 vs printed D(D-1)/4 - D  [DIFFER]; "
      f"separate -D Lambda lap: derived present, printed absent [DIFFER]")

print("== (54) second line (coefficients of H a d_0, ln(aa') a^2 Box, ln(aa') H a d_0, ln(aa') lap, H^2 a^2) ==")
pb = res['eq54']['paper_basis']
print(f"  derived: Had0 {pb['Had0']}, ln a2Box {pb['ln_a2Box']}, ln Had0 {pb['ln_Had0']}, ln lap {pb['ln_lap']}, H2a2 {pb['H4a2']}")
pp = P['eq54b']
print(f"  printed: Had0 {pp['Had0']}, ln a2Box {pp['ln_a2Box']}, ln Had0 {pp['ln_Had0']}, ln lap {pp['ln_lap']}, H2a2 0  [DIFFER]")

print("== (57): bracket coefficients, prefactor i kappa^2 k/H^2 ==")
e57 = res['eq57']
lau = res['eq57_laurent']
p57 = P['eq57']
pole_d = {'Box': lau['a2Box'][0]/2, 'd0': lau['Had0'][0]/2, 'lap': lau['lap'][0]/2}
lnd = {'Box': e57['ln_a2Box'].subs(D, 4), 'd0': e57['ln_Had0'].subs(D, 4), 'lap': e57['ln_lap'].subs(D, 4)}
for kk, lab in (('Box', 'H^2 a^2 Box (printed a^{D/2})'), ('d0', 'H^3 a d_0 (printed a^{D/2-1})'), ('lap', 'H^2 lap')):
    pres = sp.simplify(p57[kk]['pole'].subs(D, 4))
    print(f"  {lab:32s}: Pc-coefficient at D=4 derived {pole_d[kk]!s:4s} printed {pres!s:4s} "
          f"[{yes(sp.simplify(pole_d[kk] - pres) == 0)}]; ln(aa') coeff derived {lnd[kk]!s:4s} printed {p57[kk]['ln']!s:5s} "
          f"[{yes(sp.simplify(lnd[kk] - p57[kk]['ln']) == 0)}]")
print(f"  H^4 a^2 (finite)               : derived {lau['H4a2'][1]}  printed 0  [{yes(lau['H4a2'][1] == 0)}]")
nonPc = {kk: sp.factor(sp.expand(e57[kk]).subs(Pc, 0)) for kk in ('a2Box', 'Had0', 'lap')}
print(f"  non-Pc parts of the exact-D coefficients (all O(D-4), from the B/C propagators): {nonPc}")
print(f"  H^3 a d_0 finite constant      : derived 0 (beyond Pc x exact-D coefficient)  printed -1/2  [DIFFER]")
print("  exact-D derived coefficients:")
for kk, vv in e57.items():
    print(f"     {kk:9s}: {sp.factor(vv)}")

print("== reading with the printed (17) third coefficient (-i/4) instead of the (14) value (-i/2) ==")
alt = DV.assemble({'q14': dict(INPUTS['q14'], h_hmn=sp.Rational(-1, 4))})
print("  (53) A-part brackets:", {kk: alt['eq53'][kk] for kk in ('coef_dmu_Lambda_dmu', 'coef_Lambda_lap')})
print("  (57) Pc-coefficients:", {kk: sp.factor(alt['eq57'][kk]) for kk in ('a2Box', 'Had0', 'lap')})
print("  -> 1/(D-3) does not cancel; this is not the printed (53)")
