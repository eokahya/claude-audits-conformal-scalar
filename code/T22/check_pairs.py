"""check_pairs.py -- one- and two-change diagnostics for the Tables whose printed exact-D coefficients
are not reproduced by their printed rows (Paper B Tables XXIV-XXX).

Purpose
    For each mismatching table (and for the plausible reading variants), search all single changes and
    all pairs of changes of the kind
        * flip the sign of / drop / double one printed term in one row,
        * the same for a term of an nA row together with its copy in the nC row,
        * flip / drop one header coefficient, or replace it by another +-C_i,
    for one that reproduces simultaneously the printed coefficients of (1/y)^D, (1/y)^{D-1} and
    (1/y)^{D-2}.  The search is numerical (exact rational arithmetic at D = 5, 7, 9, 11, 13: five
    points determine agreement of the rational functions involved only heuristically), and every hit is
    re-verified symbolically in general D.  For each hit the corresponding finite D=4 1/y coefficient is
    recomputed with derived.assemble.
    This is a diagnostic: a hit shows that a single misprint CAN explain the printed Total; it does
    not prove which misprint occurred.
Inputs: printed_inputs (rows, headers), printed_targets (only as the search target).
Expected result: see expected_output/check_pairs.txt.   Runtime: about 2-4 min.
"""
import itertools
import sympy as sp
import derived
import printed_inputs as pi_
from printed_targets import PRINTED
from engine import to_expr, toK, D

KEYS = ["c_D", "c_Dm1", "c_Dm2"]
PTS = [5, 7, 9, 11, 13]
C = pi_.C_PRINTED


def numvec(expr_vec):
    return tuple(sp.Rational(e.subs(D, p)) for e in expr_vec for p in PTS)


def symvec(f):
    return [sp.together(to_expr(f.coeff(-2, j))) for j in (0, 1, 2)]


def options(op, rowset, hdrs):
    """list of (description, symbolic delta-vector) for every single change"""
    opts = []
    terms = {}
    for coef, lab in hdrs[op]:
        cK = toK(sp.sympify(coef).subs(C))
        for t in sp.Add.make_args(rowset[op][lab]):
            v = symvec(derived.eval_row(t, "4A" if lab == "delta4A" else lab).scale(cK))
            terms[(lab, t)] = v
    groups = {}
    for (lab, t), v in terms.items():
        groups[((lab,), t)] = v
        if lab in ("3A", "4A") and (lab[0] + "C", t) in terms:
            v2 = terms[(lab[0] + "C", t)]
            groups[((lab, lab[0] + "C"), t)] = [a + b for a, b in zip(v, v2)]
    for (labs, t), v in groups.items():
        if all(x == 0 for x in v):
            continue
        for mult, name in ((-2, "flip"), (-1, "drop"), (1, "double")):
            opts.append(("%s %s in f(%s)" % (name, t, "+".join(labs)), [mult * a for a in v],
                         ("term", labs, t, mult)))
    Cs = [pi_.C1, pi_.C2, pi_.C3, pi_.C4]
    for coef, lab in hdrs[op]:
        base = symvec(derived.eval_row(rowset[op][lab], "4A" if lab == "delta4A" else lab))
        alts = [(-coef, "flip"), (0, "drop")] + [(sg * c, "-> %s" % (sg * c)) for c in Cs for sg in (1, -1)
                                                 if sg * c != coef]
        for newc, name in alts:
            dc = sp.sympify(newc - coef).subs(C)
            opts.append(("header %s %s*f(%s)" % (name, coef, lab), [dc * b for b in base], ("hdr", lab, coef, newc)))
    return opts


def apply_changes(op, rowset, hdrs, changes):
    rs = {k: dict(v) for k, v in rowset.items()}
    hs = {k: list(v) for k, v in hdrs.items()}
    for ch in changes:
        if ch[0] == "term":
            _, labs, t, mult = ch
            for lab in labs:
                rs[op][lab] = rs[op][lab] + mult * t
        else:
            _, lab, coef, newc = ch
            hs[op] = [((newc if (l_ == lab and c_ == coef) else c_), l_) for c_, l_ in hs[op]]
    return rs, hs


def search(op, variant, label):
    rowset, hdrs = pi_.rows(variant), pi_.headers(variant)
    res = derived.assemble({"variant": variant})[op]
    target = [sp.sympify(PRINTED[op][k]) - res[k] for k in KEYS]
    print("\n=== Table %s (%s), %s ===" % (pi_.TABLE_OF[op], op, label))
    print("  printed - derived:", [sp.factor(x) for x in target])
    if all(sp.simplify(x) == 0 for x in target):
        print("  already reproduced")
        return
    tn = numvec(target)
    opts = options(op, rowset, hdrs)
    nv = [numvec(v) for _, v, _ in opts]
    print("  %d single-change options" % len(opts))
    hits = []
    for i, v in enumerate(nv):
        if v == tn:
            hits.append((i,))
    for i, j in itertools.combinations(range(len(opts)), 2):
        if opts[i][2][:3] == opts[j][2][:3]:
            continue
        if tuple(a + b for a, b in zip(nv[i], nv[j])) == tn:
            hits.append((i, j))
    good = []
    for h in hits:
        vs = [sum(opts[i][1][k] for i in h) for k in range(3)]
        if all(sp.simplify(vs[k] - target[k]) == 0 for k in range(3)):
            good.append(h)
    print("  hits verified symbolically: %d (singles %d, pairs %d)"
          % (len(good), sum(len(h) == 1 for h in good), sum(len(h) == 2 for h in good)))
    for h in good[:12]:
        rs, hs = apply_changes(op, rowset, hdrs, [opts[i][2] for i in h])
        t = derived.assemble({"variant": variant, "rows": rs, "headers": hs})[op]
        print("   -", " AND ".join(opts[i][0] for i in h))
        print("       then D=4: %s/y + %s ln(y)/y  (printed %s/y)" % (t["fin"], t["log"], PRINTED[op]["fin"]))
    if len(good) > 12:
        print("   ... (%d more)" % (len(good) - 12))


if __name__ == "__main__":
    for op in ["gamma1", "gamma2", "gamma3", "eps2", "eps3"]:
        search(op, {}, "default readings")
    search("eps1", {}, "default readings")
    search("eps1", {"XXVIII_hdr": "regular"}, "regular header")
    search("eps1", {"XXVIII_hdr": "regular", "XXVIII_4C": "corrected"}, "regular header, 4C corrected")
    search("eps3", {"XXX_4A": "added"}, "+C4 f(4A) added")
