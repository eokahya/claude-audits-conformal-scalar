"""check_09_transcription.py -- T29 sequential pass: corrected_inputs.py equals the stored corrected outputs of its
owner tasks (files are only READ):
  ../T28/expected_output/derived.txt   'renormalized_local_D4' (Delta c structure of C (43')) and
                                        'finite_local_bracket_corrected' (no 9/40, no ln(aa'), constant 2)
  ../T10/expected_output/derived.txt   renormalized family with the literal vertices (B, C convention), at D = 4
  ../T03/expected_output/derived.txt   final 4-point term 2 i kappa^2 H^4 a^2/(16 pi^2) delta^4
  ../T25/expected_output/corrected_outputs.json   R2 totals of S7, S9 -> finite d7, d9 at D = 4
  ../T01/expected_output/derived.txt   hand-off: mode operators in the rescaled and the physical frame
Structure map (T10 S_j <-> T29 key, inside i kappa^2 a^2 (...) delta^4):
  S1 box2, S2 H2box, S3 H4, S4 lap, S5 d0box, S6 d0, S7 lapbox, S9 Hlapd0.
Expected: every comparison prints True.   Runtime: < 2 s.
"""
import os
import re
import json
import sympy as sp
from printed_inputs import eps, Dc1, Dc2, Dc3, Dc4
from corrected_inputs import CORRECTED_INPUTS, D7_R2, D9_R2, FOUR_POINT_H4
import derived as dv

HERE = os.path.dirname(os.path.abspath(__file__))
SMAP = {'S1': 'box2', 'S2': 'H2box', 'S3': 'H4', 'S4': 'lap', 'S5': 'd0box', 'S6': 'd0'}
D = sp.Symbol('D')
LOC = {'Delta_c1': Dc1, 'Delta_c2': Dc2, 'Delta_c3': Dc3, 'Delta_c4': Dc4,
       'Dc1': Dc1, 'Dc2': Dc2, 'Dc3': Dc3, 'Dc4': Dc4, 'D': D}


def read(*parts):
    with open(os.path.join(HERE, '..', *parts)) as f:
        return f.read()


def main():
    allok = True
    # ---------------- T28
    t28 = read('T28', 'expected_output', 'derived.txt')
    line = [ln for ln in t28.splitlines() if 'renormalized_local_D4:' in ln][0]
    pairs = dict(re.findall(r"'(S\d)':\s*([^,}]+)", line))
    ok = True
    for S, key in SMAP.items():
        val = sp.sympify(pairs[S], locals=LOC)
        mine = CORRECTED_INPUTS['local_A'][key]
        if key == 'H4':
            mine = mine - FOUR_POINT_H4*eps          # the 4-point constant is listed separately in T28
        ok &= sp.simplify(val - mine) == 0
        print('   T28 %s (%s): stored %-22s corrected_inputs %-22s %s' % (S, key, val, mine, sp.simplify(val - mine) == 0))
    allok &= ok
    line = [ln for ln in t28.splitlines() if 'finite_local_bracket_corrected:' in ln][0]
    fin = {kk: sp.sympify(vv) for kk, vv in re.findall(r"'(\w+)':\s*([^,}]+)", line)}
    ok = (fin['H4'] == FOUR_POINT_H4 and all(fin[kk] == 0 for kk in fin if kk != 'H4')
          and CORRECTED_INPUTS['local_B'] == {})
    print('   T28 finite local bracket: %s ; corrected_inputs: constant %s, local_B = %s  -> %s'
          % (fin, FOUR_POINT_H4, CORRECTED_INPUTS['local_B'], ok))
    allok &= ok
    # ---------------- T10
    t10 = read('T10', 'expected_output', 'derived.txt')
    line = [ln for ln in t10.splitlines() if 'renormalized family (B, C convention, literal vertices)' in ln][0]
    lst = re.search(r'\[(.*?)\]', line).group(1).split(', ')
    vals = [sp.sympify(s, locals=LOC).subs(D, 4) for s in lst]
    keys = ['box2', 'H2box', 'H4', 'lap', 'd0box', 'd0']
    ok = True
    for kkey, vv in zip(keys, vals):
        mine = CORRECTED_INPUTS['local_A'][kkey] - (FOUR_POINT_H4*eps if kkey == 'H4' else 0)
        ok &= sp.simplify(vv - mine) == 0
    print('   T10 renormalized family at D = 4: %s -> equals corrected_inputs Delta c part: %s' % (vals, ok))
    allok &= ok
    # ---------------- T03
    t03 = read('T03', 'expected_output', 'derived.txt')
    m = re.search(r'final: -iM\^2_4pt =\s+([0-9/]+) \* i kappa\^2 H\^4 a\^2/\(16 pi\^2\) delta\^4', t03)
    ok = m is not None and sp.Rational(m.group(1)) == FOUR_POINT_H4
    print('   T03 4-point coefficient: stored %s, corrected_inputs %s -> %s' % (m.group(1) if m else None, FOUR_POINT_H4, ok))
    allok &= ok
    # ---------------- T25 (R2 bookkeeping)
    t25 = json.loads(read('T25', 'expected_output', 'corrected_outputs.json'))
    w = (D - 2)/(8*(D - 1))
    G = sp.gamma(D/2)/((D - 4)*(D - 3))
    d7 = sp.limit(w*G*sp.sympify(t25['totals_R2']['S7'], locals=LOC), D, 4)
    d9 = sp.limit(w*G*sp.sympify(t25['totals_R2']['S9'], locals=LOC), D, 4)
    ok = d7 == D7_R2 and d9 == D9_R2
    print('   T25 R2 finite d7, d9 (units 1/(4 pi)^2): stored -> %s, %s ; corrected_inputs %s, %s -> %s'
          % (d7, d9, D7_R2, D9_R2, ok))
    allok &= ok
    # ---------------- T01 hand-off: mode operators
    t01 = read('T01', 'expected_output', 'derived.txt')
    resc = [ln for ln in t01.splitlines() if 'mode_operator_rescaled_D4' in ln][0]
    phys = [ln for ln in t01.splitlines() if 'mode_operator_physical_D4' in ln][0]
    c2, c1, c0 = dv.assemble(CORRECTED_INPUTS)['t_operator']
    ok = ('(d_t^2 + H d_t + k^2/a^2)' in resc and '-a^{-2}' in resc and c1 == 1
          and '(d_t^2 + 3H d_t + 2H^2 + k^2/a^2)' in phys and '-a^{-4}' in phys)
    print('   T01 hand-off: %s' % resc.strip())
    print('                 %s' % phys.strip())
    print('   T29 derived friction coefficient c = %s; consistent with T01: %s' % (c1, ok))
    allok &= ok
    print('ALL TRANSCRIPTIONS CONFIRMED' if allok else 'SOME TRANSCRIPTION DIFFERS')
    return allok


if __name__ == '__main__':
    main()
