import Base
import ../bend-collections/src/math/f64.bend as D

# C99 hexadecimal floating-point text, read and written exactly.
#
#   read(s)    the binary64 that `s` names: [+-]0x1.<hex>p<exp> (a normal
#              number), [+-]0x0.<hex>p-1022 (a subnormal), [+-]0x0p+0, inf
#              and nan, as glibc's printf("%a") and C sources write them.
#              None for text that is not one, or names a number binary64
#              cannot hold exactly (more than 13 fraction digits, an
#              exponent out of range).
#   word(s)    a 64-bit hexadecimal integer, 0x<1..16 digits>, as its two
#              32-bit words: the tables of glibc's data files.
#   bits(x)    x's bit pattern, 0xHHHHHHHH_LLLLLLLL.
#
# Exact by construction: the fraction digits are the significand's bits and
# the exponent is copied; nothing is rounded.

# an exponent: negative?, magnitude
type Ex is Data:
  Ex{neg: Bool, mag: Nat}

# a 64-bit word as (hi, lo)
type Words is Data:
  Words{hi: U32, lo: U32}

# ---- characters ----

def val.pick(+c: U32, dec: Bool, low: Bool, up: Bool) -> U32:
  match dec low up:
    case True{} _ _:
      (c - 48 : U32)
    case False{} True{} _:
      (c - 87 : U32)
    case False{} False{} True{}:
      (c - 55 : U32)
    case False{} False{} False{}:
      16

# a character code's hexadecimal value, or 16 when it is no hex digit
def val(+c: U32) -> U32:
  dec = Bool.and(U32.is_le(48, c), U32.is_le(c, 57))
  low = Bool.and(U32.is_le(97, c), U32.is_le(c, 102))
  up = Bool.and(U32.is_le(65, c), U32.is_le(c, 70))
  val.pick(c, dec, low, up)

def codes(s: String) -> List<&2, U32>:
  match s:
    case SNil{}:
      []
    case SCon{h, t}:
      Char.to_u32(h) <> codes(t)

def is_prefix(p: List<&2, U32>, cs: List<&2, U32>) -> Bool:
  match p:
    case Nil{}:
      True{}
    case Con{+a, pt}:
      match cs:
        case Nil{}:
          False{}
        case Con{+c, t}:
          Bool.and(U32.is_eq(a, c), is_prefix(pt, t))

# ---- digits ----

def digits.cons(+d: U32, r: List<&2, U32> & List<&2, U32>) -> List<&2, U32> & List<&2, U32>:
  (ds, rest) = r
  (d <> ds, rest)

def digits.at(+c: U32, t: List<&2, U32>, +d: U32, ok: Bool, r: List<&2, U32> & List<&2, U32>) -> List<&2, U32> & List<&2, U32>:
  match ok:
    case True{}:
      digits.cons(d, r)
    case False{}:
      ([], c <> t)

# the hex digits up to the first non-digit: (values, rest)
def digits(cs: List<&2, U32>) -> List<&2, U32> & List<&2, U32>:
  match cs:
    case Nil{}:
      ([], [])
    case Con{+c, +t}:
      digits.at(c, t, val(c), U32.is_lt(val(c), 16), digits(t))

# hex digit values as a U32 (the last 8 count)
def word32(ds: List<&2, U32>, +acc: U32) -> U32:
  match ds:
    case Nil{}:
      acc
    case Con{+d, t}:
      word32(t, (acc * 16 + d : U32))

def pad.cons(+d: U32, m: Maybe<&2, List<&2, U32>>) -> Maybe<&2, List<&2, U32>>:
  match m:
    case Some{t}:
      Some{d <> t}
    case None{}:
      None{}

# n digits, right-padded with zeros; None past n
def pad(n: Nat, ds: List<&2, U32>) -> Maybe<&2, List<&2, U32>>:
  match n:
    case 0n:
      Bool.pick(Maybe<&2, List<&2, U32>>, List.is_empty(&2, U32, ds), Some{[]}, None{})
    case 1n+p:
      match ds:
        case Nil{}:
          pad.cons(0, pad(p, []))
        case Con{+d, t}:
          pad.cons(d, pad(p, t))

# the 52 fraction bits (hi 20, lo 32) of 13 hex digits
def frac.words(+ds: List<&2, U32>) -> Words:
  Words{word32(List.take(&2, U32, ds, 5n), 0), word32(List.drop(&2, U32, ds, 5n), 0)}

# ---- the exponent ----

def dec.at(ok: Bool, r: Maybe<&2, Nat>) -> Maybe<&2, Nat>:
  match ok:
    case True{}:
      r
    case False{}:
      None{}

def dec.go(cs: List<&2, U32>, +acc: Nat) -> Maybe<&2, Nat>:
  match cs:
    case Nil{}:
      Some{acc}
    case Con{+c, t}:
      dec.at(Bool.and(U32.is_le(48, c), U32.is_le(c, 57)), dec.go(t, Nat.add(Nat.mul(acc, 10n), U32.to_nat((c - 48 : U32)))))

def exponent.sign(neg: Bool, m: Maybe<&2, Nat>) -> Maybe<&2, Ex>:
  match m:
    case Some{+n}:
      Some{Ex{neg, n}}
    case None{}:
      None{}

def exponent.at(+c: U32, t: List<&2, U32>, minus: Bool, plus: Bool) -> Maybe<&2, Ex>:
  match minus plus:
    case True{} _:
      exponent.sign(True{}, dec.go(t, 0n))
    case False{} True{}:
      exponent.sign(False{}, dec.go(t, 0n))
    case False{} False{}:
      exponent.sign(False{}, dec.go(c <> t, 0n))

def exponent(cs: List<&2, U32>) -> Maybe<&2, Ex>:
  match cs:
    case Nil{}:
      None{}
    case Con{+c, t}:
      exponent.at(c, t, U32.is_eq(c, 45), U32.is_eq(c, 43))

# ---- assembling the number ----

def sign(neg: Bool) -> U32:
  Bool.pick(U32, neg, 2147483648, 0)

def normal.at(+s: U32, +fh: U32, +fl: U32, +biased: Nat, ok: Bool) -> Maybe<&2, D.F64>:
  match ok:
    case True{}:
      Some{D.of_bits((s + U32.from_nat(biased) * 1048576 + fh : U32), fl)}
    case False{}:
      None{}

# 0x1.<frac>p<e>: the biased exponent e + 1023 must lie in 1..2046
def normal(+s: U32, +fh: U32, +fl: U32, neg: Bool, +m: Nat) -> Maybe<&2, D.F64>:
  match neg:
    case False{}:
      normal.at(s, fh, fl, Nat.add(1023n, m), Nat.is_le(m, 1023n))
    case True{}:
      normal.at(s, fh, fl, Nat.sub(1023n, m), Nat.is_lt(m, 1023n))

def sub.at(+s: U32, +fh: U32, +fl: U32, ok: Bool) -> Maybe<&2, D.F64>:
  match ok:
    case True{}:
      Some{D.of_bits((s + fh : U32), fl)}
    case False{}:
      None{}

# 0x0.<frac>p-1022, or a zero
def subnormal(+s: U32, +fh: U32, +fl: U32, neg: Bool, +m: Nat) -> Maybe<&2, D.F64>:
  zero = Bool.and(U32.is_zero(fh), U32.is_zero(fl))
  sub.at(s, fh, fl, Bool.or(zero, Bool.and(neg, Nat.is_eq(m, 1022n))))

def body.kind(+s: U32, +fh: U32, +fl: U32, neg: Bool, +m: Nat, one: Bool) -> Maybe<&2, D.F64>:
  match one:
    case True{}:
      normal(s, fh, fl, neg, m)
    case False{}:
      subnormal(s, fh, fl, neg, m)

def body.words(+s: U32, fw: Words, ex: Ex, one: Bool) -> Maybe<&2, D.F64>:
  Words{+fh, +fl} = fw
  Ex{neg, +m} = ex
  body.kind(s, fh, fl, neg, m, one)

def body.parts(+s: U32, +lead: U32, f: Maybe<&2, List<&2, U32>>, e: Maybe<&2, Ex>) -> Maybe<&2, D.F64>:
  match f e:
    case Some{ds} Some{ex}:
      body.words(s, frac.words(ds), ex, U32.is_eq(lead, 1))
    case _ _:
      None{}

def body.p.at(+s: U32, +lead: U32, ds: List<&2, U32>, t: List<&2, U32>, ok: Bool) -> Maybe<&2, D.F64>:
  match ok:
    case True{}:
      body.parts(s, lead, pad(13n, ds), exponent(t))
    case False{}:
      None{}

# after the fraction: 'p' and the exponent
def body.p(+s: U32, +lead: U32, ds: List<&2, U32>, rest: List<&2, U32>) -> Maybe<&2, D.F64>:
  match rest:
    case Nil{}:
      None{}
    case Con{+c, t}:
      body.p.at(s, lead, ds, t, Bool.or(U32.is_eq(c, 112), U32.is_eq(c, 80)))

def body.frac(+s: U32, +lead: U32, r: List<&2, U32> & List<&2, U32>) -> Maybe<&2, D.F64>:
  (ds, rest) = r
  body.p(s, lead, ds, rest)

def body.point.at(+s: U32, +lead: U32, +c: U32, t: List<&2, U32>, point: Bool) -> Maybe<&2, D.F64>:
  match point:
    case True{}:
      body.frac(s, lead, digits(t))
    case False{}:
      body.p(s, lead, [], c <> t)

def body.point(+s: U32, +lead: U32, cs: List<&2, U32>) -> Maybe<&2, D.F64>:
  match cs:
    case Nil{}:
      None{}
    case Con{+c, t}:
      body.point.at(s, lead, c, t, U32.is_eq(c, 46))

def body.lead.at(+s: U32, +d: U32, t: List<&2, U32>, ok: Bool) -> Maybe<&2, D.F64>:
  match ok:
    case True{}:
      body.point(s, d, t)
    case False{}:
      None{}

# after "0x": the lead digit (0 or 1)
def body.lead(+s: U32, cs: List<&2, U32>) -> Maybe<&2, D.F64>:
  match cs:
    case Nil{}:
      None{}
    case Con{+c, t}:
      body.lead.at(s, val(c), t, U32.is_lt(val(c), 2))

def unsigned.pick(+s: U32, cs: List<&2, U32>, inf: Bool, nan: Bool, hex: Bool) -> Maybe<&2, D.F64>:
  match inf nan hex:
    case True{} _ _:
      Some{D.of_bits((s + 2146435072 : U32), 0)}
    case False{} True{} _:
      Some{D.of_bits((s + 2146959360 : U32), 0)}
    case False{} False{} True{}:
      body.lead(s, List.drop(&2, U32, cs, 2n))
    case False{} False{} False{}:
      None{}

def unsigned(+s: U32, +cs: List<&2, U32>) -> Maybe<&2, D.F64>:
  inf = is_prefix(codes("inf"), cs)
  nan = is_prefix(codes("nan"), cs)
  hex = Bool.or(is_prefix(codes("0x"), cs), is_prefix(codes("0X"), cs))
  unsigned.pick(s, cs, inf, nan, hex)

def read.sign(+c: U32, t: List<&2, U32>, minus: Bool, plus: Bool) -> Maybe<&2, D.F64>:
  match minus plus:
    case True{} _:
      unsigned(sign(True{}), t)
    case False{} True{}:
      unsigned(0, t)
    case False{} False{}:
      unsigned(0, c <> t)

def read.codes(cs: List<&2, U32>) -> Maybe<&2, D.F64>:
  match cs:
    case Nil{}:
      None{}
    case Con{+c, t}:
      read.sign(c, t, U32.is_eq(c, 45), U32.is_eq(c, 43))

def read(s: String) -> Maybe<&2, D.F64>:
  read.codes(codes(s))

# ---- 64-bit hexadecimal integers ----

def word.at(+ds: List<&2, U32>, +n: Nat) -> Maybe<&2, Words>:
  +k = Nat.sub(n, Nat.min(n, 8n))
  Some{Words{word32(List.take(&2, U32, ds, k), 0), word32(List.drop(&2, U32, ds, k), 0)}}

def word.split(+ds: List<&2, U32>, +n: Nat, ok: Bool) -> Maybe<&2, Words>:
  match ok:
    case True{}:
      word.at(ds, n)
    case False{}:
      None{}

def word.end(r: List<&2, U32> & List<&2, U32>) -> Maybe<&2, Words>:
  (+ds, rest) = r
  +n = List.length(&2, U32, ds)
  word.split(ds, n, Bool.and(List.is_empty(&2, U32, rest), Bool.and(Nat.is_le(1n, n), Nat.is_le(n, 16n))))

def word.at0(+cs: List<&2, U32>, hex: Bool) -> Maybe<&2, Words>:
  match hex:
    case True{}:
      word.end(digits(List.drop(&2, U32, cs, 2n)))
    case False{}:
      None{}

def word(s: String) -> Maybe<&2, Words>:
  +cs = codes(s)
  word.at0(cs, Bool.or(is_prefix(codes("0x"), cs), is_prefix(codes("0X"), cs)))

# ---- writing ----

def hexdigit(+d: U32) -> Char:
  Char.from_u32(Bool.pick(U32, U32.is_lt(d, 10), (d + 48 : U32), (d + 87 : U32)))

def hex8.go(n: Nat, +w: U32, acc: String) -> String:
  match n:
    case 0n:
      acc
    case 1n+p:
      hex8.go(p, U32.shrn(w, 4n), SCon{hexdigit(U32.and(w, 15)), acc})

# a word as 8 hexadecimal digits
def hex8(+w: U32) -> String:
  hex8.go(8n, w, "")

def bits(+x: D.F64) -> String:
  "0x" ++ hex8(D.word_hi(x)) ++ "_" ++ hex8(D.word_lo(x))
