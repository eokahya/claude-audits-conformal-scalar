"""
check_09_transcription.py  --  T28 (sequential pass): confirm that corrected_inputs.py transcribes the stored corrected
outputs of the upstream tasks exactly.  READ ONLY: it opens files of the sibling folders code/T03, code/T11, code/T23,
code/T24, code/T25, code/T26, code/T27 and never writes outside code/T28.

Checked
  (a) T11 expected_output/derived.txt, block 'd_j, A convention': A's d_j closed forms (booking V5, factor 4 of T04-1);
  (b) T03 expected_output/derived.txt, 'coef_general_D': the 4-point coefficient f4(D) = FOUR_POINT_S3 * R;
  (c) T23 expected_output/derived.txt, block 'INPUTS: CORRECTED': kinetic T_k and s_k for d1..d6;
  (d) T25 expected_output/corrected_outputs.json: cross brackets (w T_j) and shares s_j, representations R3 and R2;
  (e) T24 expected_output/derived.txt: corrected Table VI, representation R (15 rows);
  (f) T26 expected_output/derived.txt, '-- corrected outputs --': corrected Table X canonical, R3, R2;
  (g) T27 corrected_inputs.py (loaded under a private module name): every shared item, incl. vertices, closed forms,
      the Table X weight.
Expected result: every comparison 'OK'.  A missing upstream file is reported as 'SKIPPED'.
Runtime: a few seconds.
"""
import os
import re
import sys
import json
import importlib.util
import sympy as sp
import corrected_inputs as CI

D = CI.D
HERE = os.path.dirname(os.path.abspath(__file__))
UP = os.path.dirname(HERE)
xs = CI.x
LOC = {'D': D, 'pi': sp.pi, 'cot': sp.cot, 'log': sp.log, 'x': xs, 'EulerGamma': sp.EulerGamma, 'gamma': sp.gamma}
results = []


def zero(e):
    return sp.simplify(sp.expand(e)) == 0


def out(tag, ok):
    results.append(ok)
    print('%-70s %s' % (tag, ok if isinstance(ok, str) else ('OK' if ok else 'DIFFER')))


def path(*p):
    return os.path.join(UP, *p)


# ------------------------------------------------------------------------------------------------- (a) T11
fn = path('T11', 'expected_output', 'derived.txt')
if os.path.exists(fn):
    txt = open(fn).read()
    blk = txt[txt.index('d_j, A convention'):]
    for k in range(1, 7):
        m = re.search(r'\n\s+d%d = (.*?)\s+Laurent' % k, blk)
        val = sp.sympify(m.group(1), locals=LOC)
        out('(a) T11 A-convention d%d (closed form, booking V5)' % k, zero(val - CI.A_D_A['S%d' % k]))
else:
    out('(a) T11', 'SKIPPED')

# ------------------------------------------------------------------------------------------------- (b) T03
fn = path('T03', 'expected_output', 'derived.txt')
if os.path.exists(fn):
    m = re.search(r'coef_general_D\s*:\s*(.*)\n', open(fn).read())
    val = sp.sympify(m.group(1), locals=LOC)
    out('(b) T03 4-point coefficient f4(D)', zero(sp.gammasimp(val - CI.FOUR_POINT_S3 * CI.R)))
else:
    out('(b) T03', 'SKIPPED')

# ------------------------------------------------------------------------------------------------- (c) T23
fn = path('T23', 'expected_output', 'derived.txt')
if os.path.exists(fn):
    blk = open(fn).read()
    blk = blk[blk.index('INPUTS: CORRECTED'):]
    for k in range(1, 7):
        m = re.search(r'\n\s+d%d \([^\n]*?\)\s+T = (.*?);\s+s = (.*?)\n' % k, blk)
        T = sp.sympify(m.group(1), locals=LOC)
        s = sp.sympify(m.group(2), locals=LOC)
        nm = 'S%d' % k
        out('(c) T23 kinetic %s: T and s' % nm, zero(T - CI.KIN_T[nm]) and zero(s - CI.KIN_S[nm]))
else:
    out('(c) T23', 'SKIPPED')

# ------------------------------------------------------------------------------------------------- (d) T25
fn = path('T25', 'expected_output', 'corrected_outputs.json')
if os.path.exists(fn):
    dj = json.load(open(fn))
    for rep in ('R3', 'R2'):
        good = True
        for j, ent in dj['d_' + rep].items():
            nm = 'S' + j
            T = sp.sympify(str(ent['bracket']), locals=LOC)
            s = sp.sympify(str(ent['share']), locals=LOC)
            good &= zero(T - CI.CROSS_T[rep][nm]) and zero(s - CI.CROSS_S[rep][nm])
        out('(d) T25 cross %s: brackets and shares S1..S9' % rep, good)
else:
    out('(d) T25', 'SKIPPED')

LABELS = {"(aa')^3 Box^3/H^2": ('aa3', 3, 0), "(aa')^3 Box^2": ('aa3', 2, 0), "(aa')^3 H^2 Box": ('aa3', 1, 0),
          "(aa')^3 H^4": ('aa3', 0, 0), "(aa')^2(a^2+a'^2) Box^3/H^2": ('aa2s', 3, 0),
          "(aa')^2(a^2+a'^2) Box^2": ('aa2s', 2, 0), "(aa')^2(a^2+a'^2) H^2 Box": ('aa2s', 1, 0),
          "(aa')^2(a^2+a'^2) H^4": ('aa2s', 0, 0), "(aa')^2 H^2 Lap": ('aa2', 0, 1),
          "(aa')^2 Lap Box": ('aa2', 1, 1), "(aa')^2 Lap Box^2/H^2": ('aa2', 2, 1),
          "(aa')(a^2+a'^2) H^2 Lap": ('aa1s', 0, 1), "(aa')(a^2+a'^2) Lap Box": ('aa1s', 1, 1),
          "(aa')(a^2+a'^2) Lap Box^2/H^2": ('aa1s', 2, 1), "(aa') Lap^2": ('aa1', 0, 2),
          "(aa')^3 Box^4/H^4": ('aa3', 4, 0), "(aa')^2(a^2+a'^2) Box^4/H^4": ('aa2s', 4, 0)}

# ------------------------------------------------------------------------------------------------- (e) T24
fn = path('T24', 'expected_output', 'derived.txt')
if os.path.exists(fn):
    lines = open(fn).read().split('\n')
    i0 = [i for i, l in enumerate(lines) if l.startswith('== corrected Table VI (representation R')][0]
    rows = {}
    for l in lines[i0 + 1:]:
        if not l.strip():
            break
        lab, val = l.split(':', 1)
        rows[LABELS[lab.strip()]] = sp.sympify(val.strip(), locals=LOC)
    keys = set(rows) | set(CI.TABLE_II_CORR)
    bad = [CI.ROW_LABEL[k] for k in keys if not zero(rows.get(k, 0) - CI.TABLE_II_CORR.get(k, 0))]
    out('(e) T24 corrected Table VI (R), %d rows' % len(rows), not bad)
else:
    out('(e) T24', 'SKIPPED')


def _t26_val(s):
    s = s.replace('ln(x)', 'log(x)').replace('^', '**')
    s = re.sub(r'\)\s+(?=[A-Za-z(])', ')*', s)
    return sp.sympify(s, locals=LOC)


# ------------------------------------------------------------------------------------------------- (f) T26
fn = path('T26', 'expected_output', 'derived.txt')
if os.path.exists(fn):
    blk = open(fn).read()
    blk = blk[blk.index('-- corrected outputs --'):]
    for rep in ('R2', 'R3', 'canonical'):
        m = re.search(r'\n\s+%s: (\{.*?\})\n' % rep, blk)
        dct = eval(m.group(1))
        rows = {LABELS[k]: _t26_val(v) for k, v in dct.items()}
        keys = set(rows) | set(CI.TABLE_III_CORR[rep])
        bad = [CI.ROW_LABEL[k] for k in keys if not zero(rows.get(k, 0) - CI.TABLE_III_CORR[rep].get(k, 0))]
        out('(f) T26 corrected Table X %-9s %2d rows' % (rep, len(rows)), not bad)
else:
    out('(f) T26', 'SKIPPED')

# ------------------------------------------------------------------------------------------------- (g) T27
fn = path('T27', 'corrected_inputs.py')
if os.path.exists(fn):
    sys.path.insert(0, path('T27'))
    try:
        spec = importlib.util.spec_from_file_location('t27_corrected_inputs', fn)
        T27 = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(T27)
    finally:
        sys.path.pop(0)
    xsub = {T27.x: xs}
    good = all(zero(T27.KIN_T[n] - CI.KIN_T[n]) and zero(T27.KIN_S[n] - CI.KIN_S[n]) for n in CI.S_NAMES)
    out('(g) T27 kinetic T, s (S1..S9)', good)
    good = all(zero(T27.CROSS_T[r][n] - CI.CROSS_T[r][n]) and zero(T27.CROSS_S[r][n] - CI.CROSS_S[r][n])
               for r in ('R3', 'R2') for n in CI.S_NAMES)
    out('(g) T27 cross T, s (R3, R2; S1..S9)', good)
    good = all(zero(sp.sympify(a) - b) for k in CI.VERTICES_CORRECTED
               for a, b in zip(T27.VERTICES_CORRECTED[k], CI.VERTICES_CORRECTED[k]))
    good &= all(zero(sp.sympify(a) - b) for a, b in zip(T27.VERTICES_PRINTED9['c2'], CI.VERTICES_PRINTED['c2']))
    out('(g) T27 vertices (corrected and printed c2)', good)
    keys = set(T27.TABLE_VI_CORR) | set(CI.TABLE_II_CORR)
    out('(g) T27 Table VI (R) = Table II\'', all(zero(sp.sympify(T27.TABLE_VI_CORR.get(k, 0)).subs(xsub)
                                                  - CI.TABLE_II_CORR.get(k, 0)) for k in keys))
    good = True
    for rep in ('canonical', 'R3', 'R2'):
        keys = set(T27.TABLE_X_CORR[rep]) | set(CI.TABLE_III_CORR[rep])
        good &= all(zero(sp.sympify(T27.TABLE_X_CORR[rep].get(k, 0)).subs(xsub) - CI.TABLE_III_CORR[rep].get(k, 0))
                    for k in keys)
    out('(g) T27 Table X (canonical, R3, R2) = Table III\'', good)
    good = all(zero(T27.CLOSED_KIN[k] - CI.CLOSED_KIN[k]) and zero(T27.CLOSED_CROSS[k] - CI.CLOSED_CROSS[k])
               for k in ('pp', 'ps', 'ss'))
    out('(g) T27 closed forms (kinetic, cross)', good)
    out('(g) T27 Table X weight = W_TABLE_III', zero(T27.W_CROSS - CI.W_TABLE_III))
else:
    out('(g) T27', 'SKIPPED')

print('ALL TRANSCRIPTIONS OK:', all(r is True for r in results if r != 'SKIPPED'))
