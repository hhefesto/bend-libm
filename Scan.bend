import Base
import ../bend-collections/src/math/f64.bend as D
import ./Dec.bend as Dec
import ../bend-json/Double.bend as DB

# glibc's scanf conversion %lf on text in memory (sscanf), as glibc 2.42's
# stdio-common/vfscanf-internal.c does it in the C locale:
#
#   lf(cs)      sscanf(cs, "%lf", &x): Eof when cs holds only white space
#               (sscanf answers EOF), Mismatch on a matching failure (it answers
#               0), or Took{x, n}: the number and how many codes the
#               conversion took, its leading white space included
#   lfs(k, cs)  sscanf(cs, "%lf %lf ...", ...) with k conversions: Lfs{eof,
#               xs}, the numbers read in order (sscanf answers how many, or
#               EOF when eof: the first conversion met only white space)
#
# %lf is not strtod. After white space and a sign it takes "nan" with an
# optional "(chars)" (letters, digits, _), or "inf" or "infinity" (any
# case), or else the longest run that keeps the shape of a number: "0x"
# then hex digits, decimal digits, one point, the exponent letter (e, or p
# after 0x) once a digit came, a sign right after it. A run of only a sign,
# of only "0x", or with an exponent letter and no digit after it fails
# (sscanf("1e") answers 0 where strtod reads 1), and so do "nan(" with no
# ")", "infin", a lone sign. The run is then given to strtod (Dec.strtod),
# which may read less of it ("0x." reads 0, and the conversion took 3
# codes); the conversion fails only when strtod reads nothing of it.
#
# The codes end where the C string ends: cut at a NUL before the call.

type Lf is Data:
  Eof{}
  Mismatch{}
  Took{x: D.F64, n: Nat}

def lower(+c: U32) -> U32:
  Bool.pick(U32, Bool.and(U32.is_le(65, c), U32.is_le(c, 90)), U32.add(c, 32), c)

def is.digit(+c: U32) -> Bool:
  Bool.and(U32.is_le(48, c), U32.is_le(c, 57))

def is.xdigit(+c: U32) -> Bool:
  +l = lower(c)
  Bool.or(is.digit(c), Bool.and(U32.is_le(97, l), U32.is_le(l, 102)))

# a char of nan's "(chars)"
def is.nchar(+c: U32) -> Bool:
  +l = lower(c)
  Bool.or(Bool.or(is.digit(c), U32.is_eq(c, 95)), Bool.and(U32.is_le(97, l), U32.is_le(l, 122)))

def len(cs: List<&2, U32>) -> Nat:
  List.length(&2, U32, cs)

# the run strtod reads: the conversion took w codes of white space and the
# run's
def converted(+w: Nat, +k: Nat, r: Dec.Got) -> Lf:
  match r:
    case Dec.Got{x, n}:
      Bool.pick(Lf, Nat.is_eq(n, 0n), Mismatch{}, Took{x, Nat.add(w, k)})

def convert(+w: Nat, +run: List<&2, U32>) -> Lf:
  converted(w, len(run), Dec.strtod(run))

# the letters ws (lower case) next, in any case: what follows them
def word(ws: List<&2, U32>, cs: List<&2, U32>) -> Maybe<&2, List<&2, U32>>:
  match ws cs:
    case Nil{} r:
      Some{r}
    case Con{w, wt} Nil{}:
      None{}
    case Con{+w, wt} Con{+c, ct}:
      Bool.pick(Maybe<&2, List<&2, U32>>, U32.is_eq(lower(c), w), word(wt, ct), None{})

# nan's "(chars)": up to and with ")" (acc reversed), None when a char is
# not one of them or the text ends first (s: 0 reading, 1 closed, 2 failed)
def paren(cs: List<&2, U32>, +acc: List<&2, U32>, +s: U32) -> Maybe<&2, List<&2, U32>>:
  match cs:
    case Nil{}:
      Bool.pick(Maybe<&2, List<&2, U32>>, U32.is_eq(s, 1), Some{List.reverse(&2, U32, acc)}, None{})
    case Con{+c, t}:
      +reading = U32.is_eq(s, 0)
      +next = Bool.pick(U32, U32.is_eq(c, 41), 1, Bool.pick(U32, is.nchar(c), 0, 2))
      paren(t, Bool.pick(List<&2, U32>, reading, c <> acc, acc), Bool.pick(U32, reading, next, s))

def nan.paren(+w: Nat, +sign: List<&2, U32>, m: Maybe<&2, List<&2, U32>>) -> Lf:
  match m:
    case None{}:
      Mismatch{}
    case Some{+p}:
      convert(w, List.concat(&2, U32, [sign, [110, 97, 110, 40], p]))

# after "nan": "(chars)" or nothing more
def nan.rest(+w: Nat, +sign: List<&2, U32>, r: List<&2, U32>) -> Lf:
  match r:
    case Con{40, t}:
      nan.paren(w, sign, paren(t, [], 0))
    case _:
      convert(w, List.append(&2, U32, sign, [110, 97, 110]))

def nan(+w: Nat, +sign: List<&2, U32>, m: Maybe<&2, List<&2, U32>>) -> Lf:
  match m:
    case None{}:
      Mismatch{}
    case Some{r}:
      nan.rest(w, sign, r)

def infinity(+w: Nat, +sign: List<&2, U32>, m: Maybe<&2, List<&2, U32>>) -> Lf:
  match m:
    case None{}:
      Mismatch{}
    case Some{r}:
      convert(w, List.append(&2, U32, sign, [105, 110, 102, 105, 110, 105, 116, 121]))

# after "inf": "inity" must follow an "i"
def inf.rest(+w: Nat, +sign: List<&2, U32>, r: List<&2, U32>) -> Lf:
  match r:
    case Con{+c, +t}:
      Bool.pick(Lf, U32.is_eq(lower(c), 105), infinity(w, sign, word([110, 105, 116, 121], t)), convert(w, List.append(&2, U32, sign, [105, 110, 102])))
    case Nil{}:
      convert(w, List.append(&2, U32, sign, [105, 110, 102]))

def inf(+w: Nat, +sign: List<&2, U32>, m: Maybe<&2, List<&2, U32>>) -> Lf:
  match m:
    case None{}:
      Mismatch{}
    case Some{r}:
      inf.rest(w, sign, r)

# ---- the run of a number ----

# what the char c does to the run: 0 ends it, 1 a digit, 2 the exponent's
# sign, 3 the exponent letter, 4 the point (h: after 0x; e: past the
# exponent letter; d: a digit since the start or the exponent letter; p: a
# point, or the exponent letter, seen; last: the run's last char)
def class(+c: U32, +h: Bool, +e: Bool, +d: Bool, +p: Bool, +last: U32) -> U32:
  +x = Bool.pick(U32, h, 112, 101)
  Bool.pick(U32, is.digit(c), 1,
    Bool.pick(U32, Bool.and(Bool.and(Bool.not(e), h), is.xdigit(c)), 1,
      Bool.pick(U32, Bool.and(Bool.and(e, U32.is_eq(last, x)), Bool.or(U32.is_eq(c, 45), U32.is_eq(c, 43))), 2,
        Bool.pick(U32, Bool.and(Bool.and(d, Bool.not(e)), U32.is_eq(lower(c), x)), 3,
          Bool.pick(U32, Bool.and(Bool.not(p), U32.is_eq(c, 46)), 4, 0)))))

# the run read (acc reversed), whether it has the exponent letter and a
# digit after it
type Run is Data:
  Run{acc: List<&2, U32>, e: Bool, d: Bool}

# (stopped: a char ended the run; the rest of the codes is walked unread)
def run(cs: List<&2, U32>, +stopped: Bool, +h: Bool, +e: Bool, +d: Bool, +p: Bool, +last: U32, +acc: List<&2, U32>) -> Run:
  match cs:
    case Nil{}:
      Run{acc, e, d}
    case Con{+c, t}:
      +k = Bool.pick(U32, stopped, 0, class(c, h, e, d, p, last))
      +go = Bool.not(U32.is_eq(k, 0))
      +ex = U32.is_eq(k, 3)
      +added = Bool.pick(U32, ex, Bool.pick(U32, h, 112, 101), c)
      run(t, Bool.not(go), h, Bool.or(e, ex), Bool.pick(Bool, U32.is_eq(k, 1), True{}, Bool.and(d, Bool.not(ex))), Bool.or(p, Bool.or(ex, U32.is_eq(k, 4))), Bool.pick(U32, go, added, last), Bool.pick(List<&2, U32>, go, added <> acc, acc))

# the run's checks, then strtod (g: the sign's codes, 0 or 1; z: the run
# began with 0x)
def number.of(+w: Nat, +g: Nat, +z: Bool, r: Run) -> Lf:
  match r:
    case Run{+acc, e, d}:
      +n = len(acc)
      +bad = Bool.or(Bool.or(Nat.is_eq(n, g), Bool.and(z, Nat.is_eq(n, Nat.add(2n, g)))), Bool.and(e, Bool.not(d)))
      Bool.pick(Lf, bad, Mismatch{}, convert(w, List.reverse(&2, U32, acc)))

# a leading 0: 0x starts a hexadecimal run, anything else is its digit
def zero(+w: Nat, +g: Nat, +sign: List<&2, U32>, t: List<&2, U32>) -> Lf:
  match t:
    case Con{+c, +u}:
      +hx = U32.is_eq(lower(c), 120)
      +start = Bool.pick(List<&2, U32>, hx, c <> 48 <> List.reverse(&2, U32, sign), 48 <> List.reverse(&2, U32, sign))
      number.of(w, g, hx, run(Bool.pick(List<&2, U32>, hx, u, Con{c, u}), False{}, hx, False{}, Bool.not(hx), False{}, Bool.pick(U32, hx, c, 48), start))
    case Nil{}:
      number.of(w, g, False{}, Run{48 <> List.reverse(&2, U32, sign), False{}, True{}})

# the first code after the sign
def body(+w: Nat, +g: Nat, +sign: List<&2, U32>, cs: List<&2, U32>) -> Lf:
  match cs:
    case Nil{}:
      Mismatch{}
    case Con{+c, +t}:
      +l = lower(c)
      Bool.pick(Lf, U32.is_eq(l, 110), nan(w, sign, word([97, 110], t)),
        Bool.pick(Lf, U32.is_eq(l, 105), inf(w, sign, word([110, 102], t)),
          Bool.pick(Lf, U32.is_eq(c, 48), zero(w, g, sign, t),
            number.of(w, g, False{}, run(Con{c, t}, False{}, False{}, False{}, False{}, False{}, 0, List.reverse(&2, U32, sign))))))

def signed(+w: Nat, cs: List<&2, U32>) -> Lf:
  match cs:
    case Nil{}:
      Eof{}
    case Con{+c, +t}:
      +s = Bool.or(U32.is_eq(c, 45), U32.is_eq(c, 43))
      body(w, Bool.pick(Nat, s, 1n, 0n), Bool.pick(List<&2, U32>, s, [c], []), Bool.pick(List<&2, U32>, s, t, Con{c, t}))

def blanked(r: List<&2, U32> & Nat) -> Lf:
  match r:
    case (+cs, +w):
      signed(w, cs)

def lf(cs: List<&2, U32>) -> Lf:
  blanked(Dec.blank(cs, 0n))

# ---- several conversions, white space between ----

type Lfs is Data:
  Lfs{eof: Bool, xs: List<&2, D.F64>}

# the last conversion
def lfs.last(r: Lf, +first: Bool) -> Lfs:
  match r:
    case Eof{}:
      Lfs{first, []}
    case Mismatch{}:
      Lfs{False{}, []}
    case Took{x, n}:
      Lfs{False{}, [x]}

def lfs.more(+x: D.F64, r: Lfs) -> Lfs:
  match r:
    case Lfs{e, xs}:
      Lfs{False{}, x <> xs}

# k more conversions after r (the one at cs)
def lfs.at(k: Nat, r: Lf, +cs: List<&2, U32>, +first: Bool) -> Lfs:
  match k:
    case 0n:
      lfs.last(r, first)
    case 1n+p:
      match r:
        case Eof{}:
          Lfs{first, []}
        case Mismatch{}:
          Lfs{False{}, []}
        case Took{+x, +n}:
          +rest = List.drop(&2, U32, cs, n)
          lfs.more(x, lfs.at(p, lf(rest), rest, False{}))

# k conversions (k at least 1)
def lfs(k: Nat, +cs: List<&2, U32>) -> Lfs:
  lfs.at(Nat.sub(k, 1n), lf(cs), cs, True{})

# ---- %f ----
#
#   f(cs)       sscanf(cs, "%f", &f): as lf, the same run, given to strtof
#               (Dec.strtof): Took{x, n} with x the float as its exact
#               double
#   fs(k, cs)   sscanf(cs, "%f %f ...", ...) with k conversions, as lfs

def f.of(r: Lf, +cs: List<&2, U32>) -> Lf:
  match r:
    case Eof{}:
      Eof{}
    case Mismatch{}:
      Mismatch{}
    case Took{x, +n}:
      Took{Dec.atoff(List.take(&2, U32, cs, n)), n}

def f(+cs: List<&2, U32>) -> Lf:
  f.of(lf(cs), cs)

def one(single: Bool, +cs: List<&2, U32>) -> Lf:
  match single:
    case True{}:
      f(cs)
    case False{}:
      lf(cs)

def xs.at(k: Nat, +single: Bool, r: Lf, +cs: List<&2, U32>, +first: Bool) -> Lfs:
  match k:
    case 0n:
      lfs.last(r, first)
    case 1n+p:
      match r:
        case Eof{}:
          Lfs{first, []}
        case Mismatch{}:
          Lfs{False{}, []}
        case Took{+x, +n}:
          +rest = List.drop(&2, U32, cs, n)
          lfs.more(x, xs.at(p, single, one(single, rest), rest, False{}))

def fs(k: Nat, +cs: List<&2, U32>) -> Lfs:
  xs.at(Nat.sub(k, 1n), True{}, f(cs), cs, True{})

# ---- %i ----
#
#   i(cs)       sscanf(cs, "%i", &n), as glibc's vfscanf reads an integer
#               of base 0: white space, a sign, then "0x" (either case)
#               for base 16, "0b" (either case, C23, glibc 2.38 on) for
#               base 2, else a 0 for base 8, else base 10; then the digits
#               of the base. No digit at all (a lone sign, nothing, a 0x or
#               0b with no digit of its base after it: "0xg", "0b2"):
#               Mismatch (Eof when only white space was there). The text
#               read goes to strtol, saturating at LONG_MAX and LONG_MIN (a
#               64-bit long), and the int keeps the low 32 bits: TookI{v,
#               n} with v the int's bits

type Ir is Data:
  EofI{}
  MismatchI{}
  TookI{v: U32, n: Nat}

def digit.of(+c: U32) -> U32:
  +l = lower(c)
  Bool.pick(U32, is.digit(c), U32.sub(c, 48), Bool.pick(U32, Bool.and(U32.is_le(97, l), U32.is_le(l, 122)), U32.sub(l, 87), 99))

# the base's digits at the start of cs: (their values, held past 2^63,
# how many)
def i.digits(cs: List<&2, U32>, +b: Nat, +acc: List<&2, Nat>, +k: Nat) -> List<&2, Nat> & Nat:
  match cs:
    case Nil{}:
      (acc, k)
    case Con{+c, t}:
      +d = U32.to_nat(digit.of(c))
      +cap = DB.db.n.shl([1n], 63n)
      +v = DB.db.n.addk(DB.db.n.mulk(acc, b), d)
      Bool.pick(List<&2, Nat> & Nat, Nat.is_lt(d, b), i.digits(t, b, Bool.pick(List<&2, Nat>, U32.is_eq(DB.db.n.cmp(v, cap), 2), DB.db.n.addk(cap, 1n), v), Nat.add(k, 1n)), (acc, k))

# the digits read (z: a 0 came first, x: then an x): what was taken
def i.end(r: List<&2, Nat> & Nat, +w: Nat, +neg: Bool, +g: Nat, +z: Bool, +x: Bool) -> Ir:
  match r:
    case (+v, +k):
      +pre = Nat.add(Bool.pick(Nat, z, 1n, 0n), Bool.pick(Nat, x, 1n, 0n))
      Bool.pick(Ir, Bool.and(Bool.or(Bool.not(z), x), Nat.is_eq(k, 0n)), MismatchI{}, TookI{Dec.atoi.of(neg, v), Nat.add(Nat.add(w, g), Nat.add(pre, k))})

def i.body(+w: Nat, +neg: Bool, +g: Nat, cs: List<&2, U32>) -> Ir:
  match cs:
    case Nil{}:
      MismatchI{}
    case Con{+c, +t}:
      +z = U32.is_eq(c, 48)
      +l = lower(Dec.head(t))
      +hx = Bool.and(z, U32.is_eq(l, 120))
      +bn = Bool.and(z, U32.is_eq(l, 98))
      +x = Bool.or(hx, bn)
      +rest = Bool.pick(List<&2, U32>, x, List.drop(&2, U32, t, 1n), Bool.pick(List<&2, U32>, z, t, Con{c, t}))
      i.end(i.digits(rest, Bool.pick(Nat, hx, 16n, Bool.pick(Nat, bn, 2n, Bool.pick(Nat, z, 8n, 10n))), [], 0n), w, neg, g, z, x)

def i.signed(+w: Nat, cs: List<&2, U32>) -> Ir:
  match cs:
    case Nil{}:
      EofI{}
    case Con{+c, +t}:
      +s = Bool.or(U32.is_eq(c, 45), U32.is_eq(c, 43))
      i.body(w, U32.is_eq(c, 45), Bool.pick(Nat, s, 1n, 0n), Bool.pick(List<&2, U32>, s, t, Con{c, t}))

def i.blanked(r: List<&2, U32> & Nat) -> Ir:
  match r:
    case (+cs, +w):
      i.signed(w, cs)

def i(cs: List<&2, U32>) -> Ir:
  i.blanked(Dec.blank(cs, 0n))
