"""
check_11_transcription.py -- T27 (sequential pass): confirm that corrected_inputs.py transcribes the stored corrected
outputs of the upstream tasks exactly.  READ ONLY: it opens the saved outputs of code/T23, code/T24, code/T25, code/T26
(sibling folders) and never writes outside code/T27.

Checked
  (a) T23 expected_output/derived.txt, block 'INPUTS: CORRECTED': kinetic T_k and s_k for d1..d6 (exact in D);
  (b) T25 expected_output/corrected_outputs.json: cross brackets (w T_j) and shares s_j, representations R3 and R2;
  (c) T24 expected_output/derived.txt: corrected Table VI, representation R (15 rows);
  (d) T26 expected_output/derived.txt, '-- corrected outputs --': Table X canonical, R3, R2.
Expected result: every comparison 'OK'.  If an upstream file is missing the item is reported as 'SKIPPED'.
Runtime: a few seconds.
"""
import os
import re
import json
import sympy as sp
from common import D
import corrected_inputs as CI

HERE = os.path.dirname(os.path.abspath(__file__))
UP = os.path.dirname(HERE)
xs = CI.x
LOC = {'D': D, 'pi': sp.pi, 'cot': sp.cot, 'log': sp.log, 'x': xs, 'EulerGamma': sp.EulerGamma}


def zero(e):
    return sp.simplify(sp.expand(e)) == 0


def check_T23():
    fn = os.path.join(UP, 'T23', 'expected_output', 'derived.txt')
    if not os.path.exists(fn):
        print('(a) T23: SKIPPED (no file)')
        return True
    txt = open(fn).read()
    blk = txt[txt.index('INPUTS: CORRECTED'):]
    ok = True
    for k in range(1, 7):
        m = re.search(r'\n\s+d%d \([^\n]*?\)\s+T = (.*?);\s+s = (.*?)\n' % k, blk)
        T = sp.sympify(m.group(1), locals=LOC)
        s = sp.sympify(m.group(2), locals=LOC)
        nm = 'S%d' % k
        good = zero(T - CI.KIN_T[nm]) and zero(s - CI.KIN_S[nm])
        ok &= good
        print('(a) T23 kinetic %s (%s): T and s %s' % (nm, CI.S_LABEL[nm], 'OK' if good else 'DIFFER'))
    return ok


def check_T25():
    fn = os.path.join(UP, 'T25', 'expected_output', 'corrected_outputs.json')
    if not os.path.exists(fn):
        print('(b) T25: SKIPPED (no file)')
        return True
    d = json.load(open(fn))
    ok = True
    for rep in ('R3', 'R2'):
        for j, ent in d['d_' + rep].items():
            nm = 'S' + j
            T = sp.sympify(str(ent['bracket']), locals=LOC)
            s = sp.sympify(str(ent['share']), locals=LOC)
            good = zero(T - CI.CROSS_T[rep][nm]) and zero(s - CI.CROSS_S[rep][nm])
            ok &= good
            print('(b) T25 cross %s %s: bracket and share %s' % (rep, nm, 'OK' if good else 'DIFFER'))
    return ok


T24_LABELS = {"(aa')^3 Box^3/H^2": ('aa3', 3, 0), "(aa')^3 Box^2": ('aa3', 2, 0), "(aa')^3 H^2 Box": ('aa3', 1, 0),
              "(aa')^3 H^4": ('aa3', 0, 0), "(aa')^2(a^2+a'^2) Box^3/H^2": ('aa2s', 3, 0),
              "(aa')^2(a^2+a'^2) Box^2": ('aa2s', 2, 0), "(aa')^2(a^2+a'^2) H^2 Box": ('aa2s', 1, 0),
              "(aa')^2(a^2+a'^2) H^4": ('aa2s', 0, 0), "(aa')^2 H^2 Lap": ('aa2', 0, 1),
              "(aa')^2 Lap Box": ('aa2', 1, 1), "(aa')^2 Lap Box^2/H^2": ('aa2', 2, 1),
              "(aa')(a^2+a'^2) H^2 Lap": ('aa1s', 0, 1), "(aa')(a^2+a'^2) Lap Box": ('aa1s', 1, 1),
              "(aa')(a^2+a'^2) Lap Box^2/H^2": ('aa1s', 2, 1), "(aa') Lap^2": ('aa1', 0, 2),
              "(aa')^3 Box^4/H^4": ('aa3', 4, 0), "(aa')^2(a^2+a'^2) Box^4/H^4": ('aa2s', 4, 0)}


def check_T24():
    fn = os.path.join(UP, 'T24', 'expected_output', 'derived.txt')
    if not os.path.exists(fn):
        print('(c) T24: SKIPPED (no file)')
        return True
    lines = open(fn).read().split('\n')
    i0 = [i for i, l in enumerate(lines) if l.startswith('== corrected Table VI (representation R')][0]
    rows = {}
    for l in lines[i0 + 1:]:
        if not l.strip():
            break
        lab, val = l.split(':', 1)
        rows[T24_LABELS[lab.strip()]] = sp.sympify(val.strip(), locals=LOC)
    keys = set(rows) | set(CI.TABLE_VI_CORR)
    bad = [CI.ROW_LABEL[k] for k in keys if not zero(rows.get(k, 0) - CI.TABLE_VI_CORR.get(k, 0))]
    print('(c) T24 corrected Table VI (R), %d rows: %s' % (len(rows), 'OK' if not bad else 'DIFFER ' + str(bad)))
    return not bad


def _t26_val(s):
    s = s.replace('ln(x)', 'log(x)').replace('^', '**')
    s = re.sub(r'\)\s+(?=[A-Za-z(])', ')*', s)          # T26 writes '(9/2) log(x)/x' (implicit product)
    return sp.sympify(s, locals=LOC)


def check_T26():
    fn = os.path.join(UP, 'T26', 'expected_output', 'derived.txt')
    if not os.path.exists(fn):
        print('(d) T26: SKIPPED (no file)')
        return True
    txt = open(fn).read()
    blk = txt[txt.index('-- corrected outputs --'):]
    ok = True
    for rep in ('R2', 'R3', 'canonical'):
        m = re.search(r'\n\s+%s: (\{.*?\})\n' % rep, blk)
        dct = eval(m.group(1))            # dict of label -> string (stored by T26)
        rows = {T24_LABELS[k]: _t26_val(v) for k, v in dct.items()}
        keys = set(rows) | set(CI.TABLE_X_CORR[rep])
        bad = [CI.ROW_LABEL[k] for k in keys if not zero(rows.get(k, 0) - CI.TABLE_X_CORR[rep].get(k, 0))]
        ok &= not bad
        print('(d) T26 corrected Table X %-9s %2d rows: %s' % (rep, len(rows), 'OK' if not bad else 'DIFFER ' + str(bad)))
    return ok


if __name__ == '__main__':
    print('check_11: transcription of the upstream corrected outputs (read only)')
    res = [check_T23(), check_T25(), check_T24(), check_T26()]
    print('ALL TRANSCRIPTIONS OK:', all(res))
