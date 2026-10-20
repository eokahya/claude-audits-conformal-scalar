"""check_independent.py -- second, independent evaluation of the T22 targets (no use of engine.py or
printed_inputs.py).

Purpose
    Recompute, for every Table XXI-XXXI, the coefficients of (1/y)^D, (1/y)^{D-1}, (1/y)^{D-2} at three
    generic numerical dimensions, and the finite D=4 coefficients of 1/y and ln(y)/y, by a method that
    shares nothing with derived.py except the printed page:
      * the rows are RE-TYPED here as plain strings in the paper's own notation (A'', A3 = A^(3),
        I2[...] = I^2[...], [FA]' = derivative of the bracket, juxtaposition = product), from the page
        images, and parsed by a small recursive-descent parser written here;
      * the C rows are produced by the textual substitution A -> C (as on the page), the one printed
        exception in Table XXVIII f(4C) being patched in by hand;
      * the propagators (32), (46)-(48) are re-transcribed as lists of (coefficient, exponent) at
        numerical D (mpmath, 40-60 digits), with pi cot(pi D/2) evaluated numerically;
      * a row is bilinear in (F, propagator) and F is a single power, so it is evaluated monomial by
        monomial: for X = y^s the row gives sum_w c_w y^{s + 1 - D/2 + w}; the slots are collected from
        the integer offsets w;
      * the D=4 finite part is obtained from D = 4 +/- 1e-15 (symmetric average) with 60 digits.
    The results are compared with derived.assemble (exact rational functions) at the same D.

Equations checked: Paper B Tables XXI-XXXI (rows -> Totals), with (32), (46)-(48), (105).
The reading variants of printed_inputs.VARIANT_DEFAULTS are re-implemented as text/header patches
    and checked the same way.
Expected result: 'ALL AGREE: True'.  Runtime: about 1-2 min.
"""
import re
import mpmath as mp

# ---------------------------------------------------------------------------
# rows, re-typed (X written as A; C rows by A -> C).  Q-type brackets written out in full.
# ---------------------------------------------------------------------------
ROWS = {
 "alpha": {"4A": "2 I3[F A3] - 2 I2[F A2]"},
 "beta1": {"4A": "2(D-2)(D-1)(I3[F A3] - I2[F A2]) + 8 I[F' A']"},
 "beta2": {"3A": "-2(D-1) I[F' A']",
           "4A": "-(D-2)^2 (I3[F A3] - I2[F A2]) - 2 I[F' A'] - 1/2(D-2)^2 [F A]"},
 "gamma1": {
   "2A": "-16(D-1)(y I[F' A'']) - 48(D-1) I2[F' A''] + 16(D-1) I[y F' A'']",
   "3A": "-(D-4)(D-1)^2 I[F' A'] + 2(D-1)(2D-17) I2[F' A''] + (D-2)(D-1)^2 I2[F'' A'] "
         "- 2(D-1)(D+5)(y I[F' A'']) + 8D(D-1) I[F' A'']",
   "4A": "-D/2(D-2)[(4y - y^2) F A'' + D(2-y) F A'] + D/4(D-2)^2(D-1)[F A] - D/4(D-2)^2(D-1) I[F' A]"
         " + 1/2(D-2)(D-1)[(4y-y^2) F A'' + D(2-y) F A'] - 1/2(D-2)^2 (y[F A'] + y I[F A'' - F'' A])"
         " - 1/4(D-2)^3(D-1)([F A] + I2[F A'' - F'' A]) + (D-2)(D-1)^2 I[F' A']"
         " + 1/2(D-2)(D-1) I[(4y-y^2) F' A'' + D(2-y) F' A'] - 1/2(D-2)^2 (y[F A]' - y I[F A'' - F'' A])"
         " - 1/4(D-2)^3(D-1)([F A] - I2[F A'' - F'' A]) + (D-2)^2 (2-y) I[F' A'] - (D-2)^2(D-1) I2[F' A']"
         " + 6(D-2)(D-1) I2[F' A''] + (D-2)(D-1)^2 I2[F'' A']"
         " - (D-2)^3(D-1)(I3[F A3] - I2[F A2]) + 2(D-2)^2 (y I2[F A3] - y I[F A2])"
         " - 2(D-1)(I3[F' A''] - I2[F' A'])"
         " + 8(y I[F' A''] - y[F' A']) - 2(D-1)(1-y)(I2[F' A''] - I[F' A']) + (4y^3 - 16y^2)[F' A']'"
         " + D(4y-8)(y[F' A'])"
         " + 2(D-2)(D-1)(y I[F' A']) - 2(D-2)(D-1) I2[F' A'] - 6(D-2)(D-1) I[F' A'] + 2(D-1)(D+3) I3[F' A'']"
         " - 24(y^2+1) I[F' A''] - 8(D-1) I[y I[F' A'']] + 8(y^2[F' A'']) - 2(D-1)^2 (y I2[F' A''])"
         " - (14D-86)(y I[F' A''])"
         " + (D-1)(12D-80) I2[F' A''] + 24(D-1)(y I[F' A'']) - 24(D-1) I[F' A''] - 24(D-1) I2[F' A'']",
   "B": "-60(D-1) I2[F' B''] - 4(D-1)(y I[F' B'']) + 4(D-1) I[y F' B''] - (D-1)(D(D-1)-4) I[F' B']"
        " + 2(D-1)(2D-23) I2[F' B''] + (D-2)(D-1)^2 I2[F'' B'] + 2(D^2-1)(y I[F' B'']) + 8D(D-1) I[F' B'']"
        " + 2(D-2)(D-1) I[F' B']"},
 "gamma2": {
   "2A": "-8(D-1) y I[F' A''] + 8(D-1) I2[F' A''] + 8(D-1) I[y F' A'']",
   "3A": "-6(D-1) y I[F' A''] + 8(D-1) I2[F' A''] + 1/2(D^2-2)(D-1) I[F' A']",
   "4A": "D/2(D-2)(D-1) I[F' A'] - (D-2)^2 y[F A]' + 4(y I[F' A''] - y[F' A']) - 14(y I[F' A''])"
         " + 16(D-1) I2[F' A''] + 4(y^2[F' A'']) + 4(D-1)(y I[F' A''])"},
 "gamma3": {
   "3A": "-(D-4)(D-1)(y I[F' A']) + (D-2)(D-1)(I[F' A'] + I[y F'' A']) - 2(D-1)(y I[F' A''] + y^2 I[F' A''])"
         " + 4(D-1) I[y F' A'']",
   "4A": "-1/4(D-2)^2 (y^2[F A]'' + y^2[F A'' - F'' A]) - 1/4(D-3)^2 (y[F A]' + y I[F A'' - F'' A])"
         " + (D-2)(D-1)(y[F' A']) + 1/4(D-2)^2(D-1)(y I[F A'' - F'' A] - y[F A]') + (D-2)(D-1) I[(y F')' A']"
         " - D(D-2)^2 (y I2[F A3] - y I[F A2]) - (D-2)^2 (y^2 I[F A3] - y^2[F A2])"
         " - 2(y I[F' A''] - y[F' A']) - 2(D-1)(y[F' A']) + 4(D-1) I[y F' A''] - 12(y[F' A'']) + 2(y^2[F' A''])",
   "B": "4(D-1)(y[F' B''])"},
 "delta": {"2A": "I3[F A3] - I2[F A2]", "3A": "I3[F A3] - I2[F A2]", "4A": "2(I3[F A3] - I2[F A2])",
           "B": "2(I3[F B3] - I2[F B2])"},
 "eps1": {
   "1A": "4(D-1) I[F' A'] - 4(D+1) I2[F' A'']",
   "2A": "4(y I[F' A']) + 2(D-1) I2[F' A'] - 4 I[F' A'] - 8 I2[y F' A''] - 4(D-5) I3[F' A''] + 4 I2[F' A'']"
         " + (D-2)(D-1)(I3[F A3] - I2[F A2])",
   "3A": "(D/2 - 1)(D-1) I2[F A''] + 1/2(D-4)(D-1) I2[F' A'] + 1/2(D(D-7)+26) I3[F' A''] - 1/2(D-2)(D-1) I3[F'' A']"
         " + 4(D-1) I[F' A'] + (D-1) I2[y F' A''] - 4(D-1) I2[F' A''] + (D-2)(D-1)(I3[F A3] - I2[F A2])",
   "4A": "-D/8(D-2)^2 I2[F A'] - 1/4(D-2) I[(4y - y^2)[F A''] + D(2-y)[F A']] + 1/4(D-2)^3 I[F A] + (D-2)^2 [F A]"
         " + 1/2(D-2)(D-1)(I2[F A''] - I2[F' A']) - 1/4(D-2) I2[(4y-y^2) F' A'' + D(2-y) F' A']"
         " - 1/2(D-1)^2 I3[F' A'] + 1/2(D-2)(D-5) I3[F' A''] - 1/2(D-2)(D-1) I3[F'' A']"
         " + 4(D-1) I[y F A'' - y I[F A'']] - (D-2) I[y^2 F A'' - y^2 I[F A'']] - 2D(D-2)(I3[F A3] - I2[F A2])"
         " + D(D-2) I[y I2[F A3] - y I[F A2]] + 2(D-2)(2D-3)(I3[F A3] - I2[F A2])"
         " + 1/2(D-3)^3 (I4[F A3] - I3[F A2]) - I[y I[F' A''] - y[F' A']] + (I3[F' A''] - I2[F' A'])"
         " - (D-2) I2[y F' A']"
         " + 3(D-2) I2[F' A'] + 4 I[F' A'] - 2 I4[F' A''] + 7 I3[F' A''] + 2 I2[y^2 F' A''] + (D-1) I2[y I[F' A'']]"
         " - 12(D-3) I3[F' A''] + I2[y F' A''] - 12 I2[y F' A''] + 12 I2[F' A'']",
   "7A": "4 I[F' A'] - 4(D+1) I2[F' A'']",
   "B": "1/2(D-2)(D-1) I2[F B''] + 3 I2[F' B'] - 4(D-7) I3[F' B''] - 2 I2[y F' B''] + 4 I2[F' B'']"
        " + 1/2(D-1)(D+2) I2[F' B'] + 1/4(2(D-2)(D-5)+64) I3[F' B''] - 1/2(D-2)(D-1) I3[F'' B']"
        " + (D-1) I2[y F' B''] - 4(D-1) I2[F' B''] + (D-2) I2[F' B']"
        " + 4(y I2[F B3] - y I[F B2]) + 2(D-2)(D-1)(I3[F B3] - I2[F B2])"},
 "eps2": {
   "2A": "2(y I[F' A']) - 2 I2[F' A'] - 6 I3[F' A''] - 4 I2[y F' A'']",
   "3A": "D/2(D/2 - 1) I2[F A''] - 6 I3[F' A'']",
   "4A": "D/4(D-2) I2[F A''] - 2(I3[F' A''] - I2[F' A']) + 2 I2[y F' A'' + y F'' A'] - 4 I[F' A'] - 10 I2[F' A'']"
         " - 2 I2[y F' A'']",
   "B": "4(y I2[F B3] - y I[F B2])"},
 "eps3": {
   "2A": "(D-2)(y I2[F A3] - y I[F A2])",
   "3A": "(D/2 - 1)(y I[F A'']) + ((D/2 - 1) - 2) I2[y F' A''] + (D-2)(y I2[F A3] - y I[F A2])",
   "4A": "1/2(D-2)(y I[F A'']) + 1/2(D-2) I2[y F' A''] + 2(D-2)(y I2[F A3] - y I[F A2]) - 2 I2[y F' A'']",
   "B": "2(y^2 I[F B3] - y^2[F B2]) + 2(D-2)(y I2[F B3] - y I[F B2])"},
 "zeta": {
   "1A": "-2(I3[F A3] - I2[F A2])",
   "2A": "-I3[F' A'] + 2 I4[F' A''] - 1/2(D-2)(I4[F A3] - I3[F A2]) - 2(I3[F A3] - I2[F A2])",
   "3A": "-1/4(D-2)(I4[F' A''] + I3[F A'']) + I4[F' A''] - 1/2(D-2)(I4[F A3] - I3[F A2]) - 2(I3[F A3] - I2[F A2])",
   "4A": "-(D-2)(I4[F A3] - I3[F A2]) - 2(I3[F A2] - I2[F A2]) + 3 I4[F' A''] - 1/4(D-2)(I4[F' A''] + I3[F A''])",
   "7A": "-2(I3[F A3] - I2[F A2])",
   "B": "-1/4(D-2) I3[F B''] - 1/2 I3[F' B'] + 2 I4[F' B''] - 1/4(D-2) I4[F' B''] - 1/2 I3[F' B'] + I4[F' B'']"
        " - (D-2)(I4[F B3] - I3[F B2]) - 4(I3[F B3] - I2[F B2])"},
}

# headers: (coefficient name with sign, row label)
HEADERS = {
 "alpha": "+C4 4A -C4 4C", "beta1": "+C4 4A -C4 4C", "beta2": "-C2 3A +C4 4A +C3 3C -C4 4C",
 "gamma1": "-C1 2A -C2 3A +C4 4A +C1 B +C3 3C -C4 4C", "gamma2": "-C1 2A -C2 3A +C4 4A +C3 3C -C4 4C",
 "gamma3": "-C2 3A +C4 4A +C1 B +C3 3C -C4 4C", "delta": "-C1 2A -C2 3A +C4 4A +C1 B +C3 3C -C4 4C",
 "eps1": "+C1 1A -C2 2A +C2 3A +C4 4A -C1 7A +C1 B +C3 3C -C4 4C",
 "eps2": "-C1 2A -C2 3A +C4 4A +C1 B +C3 3C -C4 4C", "eps3": "-C1 2A -C2 3A +C1 B +C3 3C -C4 4C",
 "zeta": "+C1 1A -C1 2A -C2 3A +C4 4A -C1 7A +C1 B +C3 3C -C4 4C",
}
TABLE = dict(zip(ROWS, ["XXI", "XXII", "XXIII", "XXIV", "XXV", "XXVI", "XXVII", "XXVIII", "XXIX", "XXX", "XXXI"]))


def row_text(op, label):
    if label in ROWS[op]:
        return ROWS[op][label]
    base = ROWS[op][label[0] + "A"]          # nC row = nA row with A -> C
    t = re.sub(r"A", "C", base)
    if op == "eps1" and label == "4C":       # printed exception: A'' kept inside this one bracket
        t2 = t.replace("I[y I[F' C''] - y[F' C']]", "I[y I[F' A''] - y[F' C']]")
        assert t2 != t
        t = t2
    return t


# ---------------------------------------------------------------------------
# tokenizer / parser -> AST
# ---------------------------------------------------------------------------
TOK = re.compile(r"\s*(?:(I[1-4]?)\[|([FABC])(3|2|''|')?|(\d+)|([Dy])|([-+/^()\[\]']))")


def tokenize(s):
    out, pos = [], 0
    s = s.strip()
    while pos < len(s):
        m = TOK.match(s, pos)
        if not m:
            raise SyntaxError("bad token at %r" % s[pos:pos + 20])
        pos = m.end()
        if m.group(1) is not None:
            n = int(m.group(1)[1:] or "1")
            out.append(("INT", n))
        elif m.group(2):
            dn = {None: 0, "'": 1, "''": 2, "2": 2, "3": 3}[m.group(3)]
            out.append(("FUN", m.group(2), dn))
        elif m.group(4):
            out.append(("NUM", int(m.group(4))))
        elif m.group(5):
            out.append(("SYM", m.group(5)))
        else:
            out.append(("OP", m.group(6)))
    return out


class Parser:
    def __init__(self, s):
        self.t = tokenize(s)
        self.i = 0

    def peek(self):
        return self.t[self.i] if self.i < len(self.t) else None

    def take(self, kind=None, val=None):
        tk = self.peek()
        if tk is None or (kind and tk[0] != kind) or (val and tk[1] != val):
            raise SyntaxError("expected %s %s got %s" % (kind, val, tk))
        self.i += 1
        return tk

    def parse(self):
        e = self.expr()
        if self.peek() is not None:
            raise SyntaxError("trailing %s" % (self.t[self.i:],))
        return e

    def expr(self):
        terms = []
        sign = 1
        tk = self.peek()
        if tk and tk[0] == "OP" and tk[1] in "+-":
            self.i += 1
            sign = -1 if tk[1] == "-" else 1
        terms.append(("mul", sign, self.term()))
        while True:
            tk = self.peek()
            if tk and tk[0] == "OP" and tk[1] in "+-":
                self.i += 1
                terms.append(("mul", -1 if tk[1] == "-" else 1, self.term()))
            else:
                break
        return ("sum", terms)

    def starts_atom(self, tk):
        return tk is not None and (tk[0] in ("INT", "FUN", "NUM", "SYM") or (tk[0] == "OP" and tk[1] in "(["))

    def term(self):
        fs = [self.factor()]
        while self.starts_atom(self.peek()):
            fs.append(self.factor())
        return fs

    def factor(self):
        a = self.atom()
        tk = self.peek()
        if tk and tk[0] == "OP" and tk[1] == "/":
            self.i += 1
            b = self.atom()
            a = ("div", a, b)
        tk = self.peek()
        if tk and tk[0] == "OP" and tk[1] == "^":
            self.i += 1
            n = self.take("NUM")[1]
            a = ("pow", a, n)
        nd = 0
        while self.peek() == ("OP", "'"):
            self.i += 1
            nd += 1
        if nd:
            a = ("der", a, nd)
        return a

    def atom(self):
        tk = self.take()
        if tk[0] == "NUM":
            return ("num", tk[1])
        if tk[0] == "SYM":
            return ("sym", tk[1])
        if tk[0] == "FUN":
            return ("fun", tk[1], tk[2])
        if tk[0] == "INT":
            e = self.expr()
            self.take("OP", "]")
            return ("int", e, tk[1])
        if tk == ("OP", "("):
            e = self.expr()
            self.take("OP", ")")
            return e
        if tk == ("OP", "["):
            e = self.expr()
            self.take("OP", "]")
            return e
        raise SyntaxError("unexpected %s" % (tk,))


# ---------------------------------------------------------------------------
# values: dict (nF, nP, w) -> mpf ; actual exponent = nF*sF + nP*sP + w
# ---------------------------------------------------------------------------
class Ctx:
    def __init__(self, Dv, sF, cF, active, sP, cP):
        self.D, self.sF, self.cF, self.active, self.sP, self.cP = Dv, sF, cF, active, sP, cP

    def expo(self, k):
        return k[0] * self.sF + k[1] * self.sP + k[2]


def v_add(a, b, s=1):
    r = dict(a)
    for k, c in b.items():
        r[k] = r.get(k, 0) + s * c
    return r


def v_mul(a, b):
    r = {}
    for k1, c1 in a.items():
        for k2, c2 in b.items():
            k = (k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2])
            r[k] = r.get(k, 0) + c1 * c2
    return r


def falling(s, n):
    r = mp.mpf(1)
    for i in range(n):
        r *= (s - i)
    return r


def ev(node, cx):
    kind = node[0]
    if kind == "sum":
        r = {}
        for _, sg, fs in node[1]:
            p = {(0, 0, 0): mp.mpf(1)}
            for f in fs:
                p = v_mul(p, ev(f, cx))
            r = v_add(r, p, sg)
        return r
    if kind == "num":
        return {(0, 0, 0): mp.mpf(node[1])}
    if kind == "sym":
        return {(0, 0, 0): cx.D} if node[1] == "D" else {(0, 0, 1): mp.mpf(1)}
    if kind == "div":
        a, b = ev(node[1], cx), ev(node[2], cx)
        assert list(b) == [(0, 0, 0)]
        return {k: c / b[(0, 0, 0)] for k, c in a.items()}
    if kind == "pow":
        a = ev(node[1], cx)
        r = {(0, 0, 0): mp.mpf(1)}
        for _ in range(node[2]):
            r = v_mul(r, a)
        return r
    if kind == "fun":
        name, n = node[1], node[2]
        if name == "F":
            return {(1, 0, -n): cx.cF * falling(cx.sF, n)}
        if name == cx.active:
            return {(0, 1, -n): cx.cP * falling(cx.sP, n)}
        return {}
    if kind == "der":
        a = ev(node[1], cx)
        for _ in range(node[2]):
            a = {(k[0], k[1], k[2] - 1): c * cx.expo(k) for k, c in a.items()}
        return a
    if kind == "int":
        a = ev(node[1], cx)
        for _ in range(node[2]):
            a = {(k[0], k[1], k[2] + 1): c / (cx.expo(k) + 1) for k, c in a.items()}
        return a
    raise ValueError(kind)


# ---------------------------------------------------------------------------
# propagators at numerical D (overall H^{D-2}/(4pi)^{D/2} set to 1)
# each entry: (kind, index, exponent, coefficient); kind 'h' (half: exponent k+1-D/2), 'i' (integer n)
# ---------------------------------------------------------------------------
NH, NI = 9, 7


def props(Dv):
    G = mp.gamma
    h = 1 - Dv / 2
    Fc = G(Dv / 2 - 1) * mp.power(4, Dv / 2 - 1)
    out = {}
    # (46)
    L = [("h", 0, h, Fc), ("h", 1, h + 1, G(Dv / 2 + 1) / (Dv / 2 - 2) * mp.power(4, Dv / 2 - 2)),
         ("i", 0, mp.mpf(0), -mp.pi * mp.cot(mp.pi * Dv / 2) * G(Dv - 1) / G(Dv / 2))]
    for n in range(1, NH):
        L.append(("i", n, mp.mpf(n), G(n + Dv - 1) / G(n + Dv / 2) / n / mp.power(4, n)))
        L.append(("h", n + 1, n - Dv / 2 + 2, -G(n + Dv / 2 + 1) / G(n + 2) / (n - Dv / 2 + 2) / mp.power(4, n - Dv / 2 + 2)))
    out["A"] = L
    # (47)
    L = [("h", 0, h, Fc)]
    for n in range(0, NH):
        L.append(("i", n, mp.mpf(n), -G(n + Dv - 2) / G(n + Dv / 2) / mp.power(4, n)))
        L.append(("h", n + 1, n - Dv / 2 + 2, G(n + Dv / 2) / G(n + 2) / mp.power(4, n - Dv / 2 + 2)))
    out["B"] = L
    # (48)
    L = [("h", 0, h, Fc)]
    for n in range(0, NH):
        L.append(("i", n, mp.mpf(n), (n + 1) * G(n + Dv - 3) / G(n + Dv / 2) / mp.power(4, n)))
        L.append(("h", n + 1, n - Dv / 2 + 2,
                  -(n - Dv / 2 + 3) * G(n + Dv / 2 - 1) / G(n + 2) / mp.power(4, n - Dv / 2 + 2)))
    out["C"] = L
    return out, h, Fc


_AST = {}


def ast(op, label):
    key = (op, label)
    if key not in _AST:
        _AST[key] = Parser(row_text(op, label)).parse()
    return _AST[key]


def slots(op, Dv):
    """{('h', j): coeff of y^{j-D}, ('i', i): coeff of y^{i-D/2}} for f_op at numerical D (N = 1)."""
    P, h, Fc = props(Dv)
    Cv = {"C1": mp.mpf(4), "C2": 4 * (Dv - 2) / (Dv - 3), "C3": 4 / (Dv - 3), "C4": 4 * (Dv - 1) / (Dv - 3)}
    toks = HEADERS[op].split()
    out = {}
    for c, lab in zip(toks[0::2], toks[1::2]):
        coef = Cv[c[1:]] * (-1 if c[0] == "-" else 1)
        node = ast(op, lab)
        for name in "ABC":
            for kind, idx, s, cP in P[name]:
                cx = Ctx(Dv, h, Fc, name, s, cP)
                val = ev(node, cx)
                for k, c_ in val.items():
                    if c_ == 0:
                        continue
                    assert k[0] == 1 and k[1] == 1, (op, lab, k)
                    w = k[2]
                    key = ("h", idx + 2 + w) if kind == "h" else ("i", idx + 1 + w)
                    out[key] = out.get(key, 0) + coef * c_
    return out


def generic(op, Dv):
    S = slots(op, Dv)
    U = mp.gamma(Dv / 2 - 1) ** 2 * mp.power(4, Dv)
    return {j: S.get(("h", j), 0) / U for j in (-2, -1, 0, 1, 2)}, S


def d4(op, e=mp.mpf("1e-15")):
    vals = []
    for sgn in (1, -1):
        Dv = 4 + sgn * e
        S = slots(op, Dv)
        U = mp.gamma(Dv / 2 - 1) ** 2 * mp.power(4, Dv)
        a3 = S.get(("h", 3), 0) / U
        b1 = S.get(("i", 1), 0) / U
        vals.append((a3 + b1, -(sgn * e) * a3 - (sgn * e) / 2 * b1))
    fin = (vals[0][0] + vals[1][0]) / 2
    lg = (vals[0][1] + vals[1][1]) / 2
    return fin, lg


# reading variants, re-implemented here as text / header patches: (op, variant dict for derived, patch)
VARIANTS = [
    ("gamma1", {"XXIV_B": "flipped"}, ("row", "B", "+ 2(D^2-1)(y I[F' B''])", "- 2(D^2-1)(y I[F' B''])")),
    ("eps1", {"XXVIII_4C": "corrected"}, ("nopatch4C",)),
    ("eps1", {"XXVIII_B": "minus"}, ("row", "B", "+ 1/2(D-1)(D+2) I2[F' B']", "- 1/2(D-1)(D+2) I2[F' B']")),
    ("eps1", {"XXVIII_hdr": "regular"}, ("hdr", "+C1 1A -C1 2A -C2 3A +C4 4A -C1 7A +C1 B +C3 3C -C4 4C")),
    ("eps3", {"XXX_4A": "added"}, ("hdr", "-C1 2A -C2 3A +C1 B +C3 3C -C4 4C +C4 4A")),
    ("zeta", {"XXXI_4A": "corrected"}, ("row", "4A", "- 2(I3[F A2] - I2[F A2])", "- 2(I3[F A3] - I2[F A2])")),
    ("zeta", {"XXXI_hdr": "delta4A"}, ("rowhdr", "d4A", "2(I3[F A3] - I2[F A2])",
                                        "+C1 1A -C1 2A -C2 3A +C4 d4A -C1 7A +C1 B +C3 3C -C4 4C")),
]


def run_variant(op, patch):
    """apply a patch to the module-level ROWS/HEADERS/row_text; return an undo function"""
    global row_text
    saved_rows, saved_hdr, saved_rt = {k: dict(v) for k, v in ROWS.items()}, dict(HEADERS), row_text
    if patch[0] == "row":
        _, lab, old, new = patch
        if old is None:
            ROWS[op][lab] = new
        else:
            assert old in ROWS[op][lab], (op, lab, old)
            ROWS[op][lab] = ROWS[op][lab].replace(old, new)
    elif patch[0] == "rowhdr":
        ROWS[op][patch[1]] = patch[2]
        HEADERS[op] = patch[3]
    elif patch[0] == "hdr":
        HEADERS[op] = patch[1]
    elif patch[0] == "nopatch4C":
        def rt(o, label, _orig=saved_rt):
            if o == "eps1" and label == "4C":
                return re.sub(r"A", "C", ROWS[o]["4A"])
            return _orig(o, label)
        row_text = rt
    _AST.clear()

    def undo():
        global row_text
        ROWS.clear()
        ROWS.update(saved_rows)
        HEADERS.clear()
        HEADERS.update(saved_hdr)
        row_text = saved_rt
        _AST.clear()
    return undo


if __name__ == "__main__":
    import sympy as sp
    import derived
    import printed_inputs as pi_
    res = derived.assemble()
    D = sp.Symbol("D")
    allok = True
    mp.mp.dps = 40
    jobs = [(op, None, None) for op in list(ROWS)] + [(op, var, patch) for op, var, patch in VARIANTS]
    for op, var, patch in jobs:
        undo = None
        if var is not None:
            t = derived.assemble({"variant": var})[op]
            undo = run_variant(op, patch)
            print("variant %s:" % var)
        else:
            t = res[op]
        line = []
        for Dv in (mp.mpf("4.3"), mp.mpf("5.7"), mp.mpf("6.9")):
            g, S = generic(op, Dv)
            for j, key in ((0, "c_D"), (1, "c_Dm1"), (2, "c_Dm2")):
                ref = mp.mpf(sp.N(t[key].subs(D, sp.Rational(str(Dv))), 45))
                ok = abs(g[j] - ref) < mp.mpf("1e-25") * (1 + abs(ref))
                allok &= ok
                if not ok:
                    line.append("D=%s %s indep %s derived %s" % (Dv, key, mp.nstr(g[j], 15), mp.nstr(ref, 15)))
            # nothing more singular than (1/y)^D, nothing more singular than y^{-D/2}... (extra slots)
            bad = [k for k, v in S.items() if ((k[0] == "h" and k[1] < 0) or (k[0] == "i" and k[1] < 1))
                   and abs(v) > mp.mpf("1e-25")]
            if bad:
                allok = False
                line.append("extra slots %s" % bad)
        mp.mp.dps = 60
        fin, lg = d4(op)
        mp.mp.dps = 40
        fin_ref = mp.mpf(sp.N(t["fin"], 45))
        lg_ref = mp.mpf(sp.N(t["log"], 45))
        ok = abs(fin - fin_ref) < mp.mpf("1e-10") and abs(lg - lg_ref) < mp.mpf("1e-10")
        allok &= ok
        print("Table %-6s %-6s generic-D slots %s | D=4: fin %s (derived %s), ln y %s (derived %s) %s"
              % (TABLE[op], op, "agree" if not line else "DIFFER", mp.nstr(fin, 12), t["fin"], mp.nstr(lg, 12),
                 t["log"], "ok" if ok else "DIFF"))
        for l_ in line:
            print("      ", l_)
        if undo:
            undo()
    print("ALL AGREE:", allok)
