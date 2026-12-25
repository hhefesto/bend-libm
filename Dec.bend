import Base
import ../bend-collections/src/math/f64.bend as D
import ../bend-json/Double.bend as DB
import ./Hex.bend as H
import ./Float32.bend as F3

# Decimal text as binary64: the double nearest the number a text names
# (ties to even), as glibc's strtod and GCC's constant folding make it (both
# round correctly). The number is worked out exactly on bend-json's big
# naturals (Double.bend's db.n: little-endian lists of 16-bit limbs), then
# rounded once, with subnormals, overflow to infinity and signed zeros as
# IEEE 754 has them.
#
#   parse(s)   Some(x) when s is a whole number's text, None otherwise:
#                [+-] digits [. digits] [(e|E) [+-] digits]
#              (a digit before or after the point), or inf, infinity or nan
#              in any case, as strtod reads them (nan is the quiet NaN
#              0x7ff80000_00000000, -nan its negation). No spaces: strtod's
#              leading ones are the caller's to cut.
#   read(s)    parse(s), or NaN when s names no number (for a constant:
#              read("-1.66666666666664880952546298448555E-01")).
#
# The work grows with the text's digits and its exponent's distance from
# them; a text whose exponent puts it far past the doubles' range (10^310
# and up, or below 10^-330) is decided without the big numbers.

# exponents of two are kept as naturals offset by K
def K() -> Nat:
  1000000n

def sign(neg: Bool) -> U32:
  match neg:
    case True{}:
      2147483648
    case False{}:
      0

# ---- the bits ----

# l0 + l1 2^16 (16-bit limbs, little-endian; a missing limb is 0)
def limb.at(+l0: Nat, ls: List<&2, Nat>) -> U32:
  match ls:
    case Nil{}:
      U32.from_nat(l0)
    case Con{+l1, t}:
      U32.from_nat(Nat.add(l0, Nat.mul(l1, 65536n)))

def low(ls: List<&2, Nat>) -> U32:
  match ls:
    case Nil{}:
      0
    case Con{+l0, t}:
      limb.at(l0, t)

# the limbs past the first two
def drop2(ls: List<&2, Nat>) -> List<&2, Nat>:
  match ls:
    case Nil{}:
      []
    case Con{l0, t}:
      match t:
        case Nil{}:
          []
        case Con{l1, u}:
          u

# q 2^(lsb - K), q below 2^53 (2^53 when rounding carried), lsb - K at
# least -1074: its bits are (lsb - K + 1074) 2^52 + q (a subnormal's field
# is 0; a carry moves the exponent up), infinity from 2047 2^52 on
def pack(+neg: Bool, +q: List<&2, Nat>, +lsb: Nat) -> D.F64:
  +b = Nat.sub(lsb, Nat.sub(K(), 1074n))
  +t = DB.db.n.add(DB.db.n.shl(DB.db.n.of(b), 52n), q, 0n)
  +hi = low(drop2(t))
  +lo = low(t)
  Bool.pick(D.F64, Bool.or(Nat.is_ge(b, 2047n), U32.is_ge(hi, 2146435072)), D.inf(neg), D.of_bits(U32.or(sign(neg), hi), lo))

# ---- rounding ----

# (q2: q shifted so its last bit is the first one dropped)
def round.cut(+neg: Bool, d: DB.db.SR, +st: Bool, +lsb: Nat) -> D.F64:
  match d:
    case DB.db.SR{+q2, +st2}:
      +q = DB.db.qr.q(DB.db.n.divk(q2, 2n))
      +half = Nat.is_eq(Nat.mod(DB.db.n.low(q2), 2n), 1n)
      +up = Bool.and(half, Bool.or(Bool.or(st2, st), Nat.is_eq(Nat.mod(DB.db.n.low(q), 2n), 1n)))
      pack(neg, Bool.pick(List<&2, Nat>, up, DB.db.n.addk(q, 1n), q), lsb)

def round.at(+neg: Bool, +q: List<&2, Nat>, +e: Nat, +st: Bool, +lsb: Nat, drop: Bool) -> D.F64:
  match drop:
    case True{}:
      round.cut(neg, DB.db.n.shr(q, Nat.sub(Nat.sub(lsb, e), 1n)), st, lsb)
    case False{}:
      pack(neg, DB.db.n.shl(q, Nat.sub(e, lsb)), lsb)

# (-1)^neg (q + something below its last bit when st) 2^(e - K), q not 0:
# the double nearest it. Its last bit's place is lsb: 53 bits below q's
# top, but never below 2^-1074 (a subnormal keeps fewer bits).
def round(+neg: Bool, +q: List<&2, Nat>, +e: Nat, +st: Bool) -> D.F64:
  +l = DB.db.n.bits(q)
  +lsb = Nat.max(Nat.sub(Nat.add(e, l), 53n), Nat.sub(K(), 1074n))
  round.at(neg, q, e, st, lsb, Nat.is_gt(lsb, e))

# ---- the value ----

# m 10^t, t at least 0: an integer (10^310 and up is past the largest
# double, 1.8 10^308, by more than its half ulp)
def big.at(+neg: Bool, +m: List<&2, Nat>, +t: Nat, far: Bool) -> D.F64:
  match far:
    case True{}:
      D.inf(neg)
    case False{}:
      round(neg, DB.db.n.mul(m, DB.db.n.pow10(t)), K(), False{})

def big(+neg: Bool, +m: List<&2, Nat>, +t: Nat) -> D.F64:
  big.at(neg, m, t, Nat.is_gt(t, 310n))

def small.at(+neg: Bool, d: DB.db.DM, +s: Nat) -> D.F64:
  match d:
    case DB.db.DM{+q, +r}:
      round(neg, q, Nat.sub(K(), s), Bool.not(DB.db.n.is0(r)))

# m / 10^u, u at least 1: m 2^s / 10^u to 55 bits at least and the
# remainder's sticky bit (below 2^b / 10^(b + 330) < 2^-1075, m of b bits,
# it is 0)
def small.go(+neg: Bool, +m: List<&2, Nat>, +u: Nat) -> D.F64:
  +p = DB.db.n.pow10(u)
  +s = Nat.add(Nat.sub(DB.db.n.bits(p), DB.db.n.bits(m)), 55n)
  small.at(neg, DB.db.n.divmod(DB.db.n.shl(m, s), p), s)

def small.far(+neg: Bool, +m: List<&2, Nat>, +u: Nat, far: Bool) -> D.F64:
  match far:
    case True{}:
      D.zero(neg)
    case False{}:
      small.go(neg, m, u)

def small(+neg: Bool, +m: List<&2, Nat>, +u: Nat) -> D.F64:
  small.far(neg, m, u, Nat.is_gt(u, Nat.add(DB.db.n.bits(m), 330n)))

# ---- the short way ----
#
# m below 2^54 (53 bits at most) and 10^k for k at most 22 are doubles
# exactly, so one IEEE multiplication or division of the two is m 10^t
# rounded once, to nearest even: the double the long way finds (Clinger's
# fast path). Most texts a program reads ("280.25", "1e-3") go this way,
# on D's arithmetic instead of big naturals.

# 10^k for k at most 22, exactly (5^22 is below 2^53)
def ten(+k: U32) -> D.F64:
  match k:
    case 0:
      D.of_bits(1072693248, 0)
    case 1:
      D.of_bits(1076101120, 0)
    case 2:
      D.of_bits(1079574528, 0)
    case 3:
      D.of_bits(1083129856, 0)
    case 4:
      D.of_bits(1086556160, 0)
    case 5:
      D.of_bits(1090021888, 0)
    case 6:
      D.of_bits(1093567616, 0)
    case 7:
      D.of_bits(1097011920, 0)
    case 8:
      D.of_bits(1100470148, 0)
    case 9:
      D.of_bits(1104006501, 0)
    case 10:
      D.of_bits(1107468383, 536870912)
    case 11:
      D.of_bits(1110919286, 3892314112)
    case 12:
      D.of_bits(1114446484, 2717908992)
    case 13:
      D.of_bits(1117925532, 3846176768)
    case 14:
      D.of_bits(1121369284, 512753664)
    case 15:
      D.of_bits(1124887541, 640942080)
    case 16:
      D.of_bits(1128383353, 937459712)
    case 17:
      D.of_bits(1131820119, 2245566464)
    case 18:
      D.of_bits(1135329645, 1733216256)
    case 19:
      D.of_bits(1138841828, 1620131072)
    case 20:
      D.of_bits(1142271773, 2025163840)
    case 21:
      D.of_bits(1145772772, 3605196624)
    case _:
      D.of_bits(1149300943, 105764242)

# m (53 bits at most) as a double, exactly: its high word 2^32 plus its
# low word (the high one is below 2^21)
def short(+m: List<&2, Nat>) -> D.F64:
  D.add(D.mul(D.of_u32(low(drop2(m))), D.of_bits(1106247680, 0)), D.of_u32(low(m)))

def signed(+neg: Bool, +x: D.F64) -> D.F64:
  match neg:
    case True{}:
      D.neg(x)
    case False{}:
      x

# m 10^t, t at least 0
def big.short(+neg: Bool, +m: List<&2, Nat>, +t: Nat, fast: Bool) -> D.F64:
  match fast:
    case True{}:
      signed(neg, D.mul(short(m), ten(U32.from_nat(t))))
    case False{}:
      big(neg, m, t)

# m / 10^u, u at least 1
def small.short(+neg: Bool, +m: List<&2, Nat>, +u: Nat, fast: Bool) -> D.F64:
  match fast:
    case True{}:
      signed(neg, D.div(short(m), ten(U32.from_nat(u))))
    case False{}:
      small(neg, m, u)

def fits(+m: List<&2, Nat>, +k: Nat) -> Bool:
  Bool.and(Nat.is_le(DB.db.n.bits(m), 53n), Nat.is_le(k, 22n))

def value.at(+neg: Bool, +m: List<&2, Nat>, +frac: Nat, +eneg: Bool, +ev: Nat, zero: Bool, up: Bool) -> D.F64:
  match zero up:
    case True{} _:
      D.zero(neg)
    case False{} True{}:
      +t = Nat.sub(ev, frac)
      big.short(neg, m, t, fits(m, t))
    case False{} False{}:
      +u = Bool.pick(Nat, eneg, Nat.add(ev, frac), Nat.sub(frac, ev))
      small.short(neg, m, u, fits(m, u))

# (-1)^neg m 10^(+-ev - frac)
def value(+neg: Bool, +m: List<&2, Nat>, +frac: Nat, +eneg: Bool, +ev: Nat) -> D.F64:
  value.at(neg, m, frac, eneg, ev, DB.db.n.is0(m), Bool.and(Bool.not(eneg), Nat.is_ge(ev, frac)))

# ---- the text ----

# what a scan has seen: phase 0 the digits before the point, 1 those after
# it, 2 an e (a sign may come), 3 the exponent's digits, 4 no number; the
# digits as a natural m, nd of them, frac of them after the point; the
# exponent: negative?, its magnitude, ne digits of it
type Scan is Data:
  Scan{+phase: U32, +m: List<&2, Nat>, +nd: Nat, +frac: Nat, +eneg: Bool, +ev: Nat, +ne: Nat}

def digit(+c: U32) -> Nat:
  U32.to_nat((c - 48 : U32))

# a 10 + c (c a digit) in one pass over a's 16-bit limbs: a carry is below
# 10, and a's top limb, not 0, stays so or carries (db.n's mulk and addk
# give the same limbs, each with a normalising pass of its own)
def ten.add(a: List<&2, Nat>, +c: Nat) -> List<&2, Nat>:
  match a:
    case Nil{}:
      Bool.pick(List<&2, Nat>, Nat.is_eq(c, 0n), [], [c])
    case Con{+x, t}:
      +s = Nat.add(Nat.mul(x, 10n), c)
      Nat.mod(s, 65536n) <> ten.add(t, Nat.div(s, 65536n))

# 0 a digit, 1 a point, 2 an e or an E, 3 a minus, 4 a plus, 5 anything else
def class(+c: U32) -> U32:
  Bool.pick(U32, Bool.and(U32.is_le(48, c), U32.is_le(c, 57)), 0, Bool.pick(U32, U32.is_eq(c, 46), 1, Bool.pick(U32, Bool.or(U32.is_eq(c, 101), U32.is_eq(c, 69)), 2, Bool.pick(U32, U32.is_eq(c, 45), 3, Bool.pick(U32, U32.is_eq(c, 43), 4, 5)))))

# in the digits (phase p, 0 or 1), a character of class k
def step.digits(+p: U32, +k: U32, +c: U32, +m: List<&2, Nat>, +nd: Nat, +frac: Nat) -> Scan:
  match k:
    case 0:
      Scan{p, ten.add(m, digit(c)), Nat.add(nd, 1n), Nat.add(frac, Bool.pick(Nat, U32.is_eq(p, 1), 1n, 0n)), False{}, 0n, 0n}
    case 1:
      Scan{Bool.pick(U32, U32.is_eq(p, 0), 1, 4), m, nd, frac, False{}, 0n, 0n}
    case 2:
      Scan{2, m, nd, frac, False{}, 0n, 0n}
    case _:
      Scan{4, m, nd, frac, False{}, 0n, 0n}

# (past 10^9 an exponent is as good as infinite)
def exp.digit(+ev: Nat, +c: U32) -> Nat:
  Nat.min(Nat.add(Nat.mul(ev, 10n), digit(c)), 1000000000n)

# in the exponent (phase p, 2 or 3), a character of class k
def step.exp(+p: U32, +k: U32, +c: U32, +m: List<&2, Nat>, +nd: Nat, +frac: Nat, +eneg: Bool, +ev: Nat, +ne: Nat) -> Scan:
  match k:
    case 0:
      Scan{3, m, nd, frac, eneg, exp.digit(ev, c), Nat.add(ne, 1n)}
    case 3:
      Scan{Bool.pick(U32, U32.is_eq(p, 2), 3, 4), m, nd, frac, True{}, ev, ne}
    case 4:
      Scan{Bool.pick(U32, U32.is_eq(p, 2), 3, 4), m, nd, frac, eneg, ev, ne}
    case _:
      Scan{4, m, nd, frac, eneg, ev, ne}

def step.at(+p: U32, +k: U32, +c: U32, +m: List<&2, Nat>, +nd: Nat, +frac: Nat, +eneg: Bool, +ev: Nat, +ne: Nat) -> Scan:
  match p:
    case 0:
      step.digits(0, k, c, m, nd, frac)
    case 1:
      step.digits(1, k, c, m, nd, frac)
    case 2:
      step.exp(2, k, c, m, nd, frac, eneg, ev, ne)
    case 3:
      step.exp(3, k, c, m, nd, frac, eneg, ev, ne)
    case _:
      Scan{4, m, nd, frac, eneg, ev, ne}

def step(+c: U32, s: Scan) -> Scan:
  match s:
    case Scan{+p, +m, +nd, +frac, +eneg, +ev, +ne}:
      step.at(p, class(c), c, m, nd, frac, eneg, ev, ne)

def scan(cs: List<&2, U32>, +s: Scan) -> Scan:
  match cs:
    case Nil{}:
      s
    case Con{+c, t}:
      scan(t, step(c, s))

def finish.at(+neg: Bool, +m: List<&2, Nat>, +frac: Nat, +eneg: Bool, +ev: Nat, ok: Bool) -> Maybe<&2, D.F64>:
  match ok:
    case True{}:
      Some{value(neg, m, frac, eneg, ev)}
    case False{}:
      None{}

# a number: a digit at least, then the end or a whole exponent
def finish(+neg: Bool, s: Scan) -> Maybe<&2, D.F64>:
  match s:
    case Scan{+p, +m, +nd, +frac, +eneg, +ev, +ne}:
      +digits = Bool.not(Nat.is_eq(nd, 0n))
      +ends = Bool.or(U32.is_le(p, 1), Bool.and(U32.is_eq(p, 3), Bool.not(Nat.is_eq(ne, 0n))))
      finish.at(neg, m, frac, eneg, ev, Bool.and(digits, ends))

def number(cs: List<&2, U32>, +neg: Bool) -> Maybe<&2, D.F64>:
  finish(neg, scan(cs, Scan{0, [], 0n, 0n, False{}, 0n, 0n}))

# ---- inf and nan ----

def lower(+c: U32) -> U32:
  Bool.pick(U32, Bool.and(U32.is_le(65, c), U32.is_le(c, 90)), U32.add(c, 32), c)

def lowers(cs: List<&2, U32>) -> List<&2, U32>:
  match cs:
    case Nil{}:
      []
    case Con{+c, t}:
      lower(c) <> lowers(t)

def same(a: List<&2, U32>, b: List<&2, U32>) -> Bool:
  match a b:
    case Nil{} Nil{}:
      True{}
    case Con{+x, at} Con{+y, bt}:
      Bool.and(U32.is_eq(x, y), same(at, bt))
    case p q:
      False{}

def word.at(cs: List<&2, U32>, +neg: Bool, inf: Bool, nan: Bool) -> Maybe<&2, D.F64>:
  match inf nan:
    case True{} _:
      Some{D.inf(neg)}
    case False{} True{}:
      Some{Bool.pick(D.F64, neg, D.neg(D.nan()), D.nan())}
    case False{} False{}:
      number(cs, neg)

def word(+cs: List<&2, U32>, +neg: Bool) -> Maybe<&2, D.F64>:
  +ls = lowers(cs)
  word.at(cs, neg, Bool.or(same(ls, H.codes("inf")), same(ls, H.codes("infinity"))), same(ls, H.codes("nan")))

def parse.sign(+c: U32, +t: List<&2, U32>, minus: Bool, plus: Bool) -> Maybe<&2, D.F64>:
  match minus plus:
    case True{} _:
      word(t, True{})
    case False{} True{}:
      word(t, False{})
    case False{} False{}:
      word(c <> t, False{})

def parse.codes(cs: List<&2, U32>) -> Maybe<&2, D.F64>:
  match cs:
    case Nil{}:
      None{}
    case Con{+c, t}:
      parse.sign(c, t, U32.is_eq(c, 45), U32.is_eq(c, 43))

def parse(s: String) -> Maybe<&2, D.F64>:
  parse.codes(H.codes(s))

def read(s: String) -> D.F64:
  Maybe.default(&2, D.F64, parse(s), D.nan())

# ---- strtod's and atoi's prefixes ----
#
#   strtod(cs)  Got{x, n}: what glibc's strtod reads at the start of the codes
#               cs, and how many codes it takes (0 when it reads no number,
#               and then x is +0): leading white space (space \t \n \v \f
#               \r), a sign, then the longest of a decimal number, a C99
#               hexadecimal one (0x1.8p3, rounded to nearest, ties to even),
#               inf or infinity, nan or nan(chars) in any case. A nan's
#               (chars) set its payload as glibc does: the low 51 bits of
#               the chars read whole by strtoull(chars, 0) (hex after 0x,
#               octal after 0), the quiet bit kept; chars that are not one
#               such number leave the default quiet NaN. The text stops at
#               the codes' end, as a C string stops at its NUL: cut a NUL
#               and what follows before the call.
#   atof(cs)    strtod(cs)'s number
#   atoi(cs)    glibc's atoi, (int) strtol(cs, NULL, 10), as the bits of a
#               32-bit int: white space, a sign, decimal digits; past the
#               range of a 64-bit long strtol answers LONG_MAX or LONG_MIN,
#               and the int keeps their low 32 bits
#
# A hexadecimal text of more than 100,000 digits is out of this reading's
# range (its exponent offsets would go below zero).

# what strtod read: the number and how many codes it took
type Got is Data:
  Got{+x: D.F64, +n: Nat}

def is.space(+c: U32) -> Bool:
  Bool.or(U32.is_eq(c, 32), Bool.and(U32.is_le(9, c), U32.is_le(c, 13)))

def is.dec(+c: U32) -> Bool:
  Bool.and(U32.is_le(48, c), U32.is_le(c, 57))

def is.word(+c: U32) -> Bool:
  Bool.or(Bool.or(is.dec(c), U32.is_eq(c, 95)), Bool.or(Bool.and(U32.is_le(65, c), U32.is_le(c, 90)), Bool.and(U32.is_le(97, c), U32.is_le(c, 122))))

# the codes after the leading white space, and how many went
def blank(cs: List<&2, U32>, +n: Nat) -> List<&2, U32> & Nat:
  match cs:
    case Nil{}:
      ([], n)
    case Con{+c, +t}:
      Bool.pick(List<&2, U32> & Nat, is.space(c), blank(t, Nat.add(n, 1n)), (Con{c, t}, n))

# how many codes at the start of cs pass the test k (0 decimal digits, 1
# hex digits, 2 octal digits, 3 nan's chars)
def run.ok(+k: U32, +c: U32) -> Bool:
  match k:
    case 0:
      is.dec(c)
    case 1:
      U32.is_lt(H.val(c), 16)
    case 2:
      Bool.and(U32.is_le(48, c), U32.is_le(c, 55))
    case _:
      is.word(c)

def run(+k: U32, cs: List<&2, U32>) -> Nat:
  match cs:
    case Nil{}:
      0n
    case Con{+c, t}:
      DB.db.if(Nat, run.ok(k, c), v => Nat.add(1n, run(k, t)), v => 0n)

def head(cs: List<&2, U32>) -> U32:
  match cs:
    case Nil{}:
      0
    case Con{+c, t}:
      c

def at(+cs: List<&2, U32>, +i: Nat) -> U32:
  head(List.drop(&2, U32, cs, i))

def take(+cs: List<&2, U32>, +n: Nat) -> List<&2, U32>:
  List.take(&2, U32, cs, n)

def skip(+cs: List<&2, U32>, +n: Nat) -> List<&2, U32>:
  List.drop(&2, U32, cs, n)

# how many codes an exponent takes at the start of cs: (e|E|p|P) [+-]
# digits (the letter given as its lower-case code), or 0
def exponent.len(+letter: U32, +cs: List<&2, U32>) -> Nat:
  +s = Bool.or(U32.is_eq(at(cs, 1n), 43), U32.is_eq(at(cs, 1n), 45))
  +d = run(0, skip(cs, Bool.pick(Nat, s, 2n, 1n)))
  Bool.pick(Nat, Bool.and(U32.is_eq(lower(head(cs)), letter), Nat.is_gt(d, 0n)), Nat.add(d, Bool.pick(Nat, s, 2n, 1n)), 0n)

# the length of the decimal number at the start of cs (no sign), or 0
def decimal.len(+cs: List<&2, U32>) -> Nat:
  +d1 = run(0, cs)
  +pt = U32.is_eq(at(cs, d1), 46)
  +d2 = Bool.pick(Nat, pt, run(0, skip(cs, Nat.add(d1, 1n))), 0n)
  +m = Nat.add(Nat.add(d1, d2), Bool.pick(Nat, pt, 1n, 0n))
  Bool.pick(Nat, Nat.is_eq(Nat.add(d1, d2), 0n), 0n, Nat.add(m, exponent.len(101, skip(cs, m))))

# ---- hexadecimal ----

# hex digits as a big natural
def hex.nat(ds: List<&2, U32>, +acc: List<&2, Nat>) -> List<&2, Nat>:
  match ds:
    case Nil{}:
      acc
    case Con{+c, t}:
      +v = H.val(c)
      hex.nat(t, Bool.pick(List<&2, Nat>, U32.is_lt(v, 16), DB.db.n.addk(DB.db.n.mulk(acc, 16n), U32.to_nat(v)), acc))

# decimal digits as a natural, held at 10^9 (an exponent that far is as
# good as infinite)
def dec.nat(ds: List<&2, U32>, +acc: Nat) -> Nat:
  match ds:
    case Nil{}:
      acc
    case Con{+c, t}:
      dec.nat(t, Bool.pick(Nat, is.dec(c), exp.digit(acc, c), acc))

# hex exponents are offset by O
def O() -> Nat:
  2000000000n

# m 2^(p - 4 f) (p signed: pneg, pmag), m not 0; e2 the top's place, offset
# by 2 10^9: past 2^1024 infinity, below 2^-1075 zero
def hex.value.at(+neg: Bool, +m: List<&2, Nat>, +pneg: Bool, +pmag: Nat, +f: Nat, +top: Nat) -> D.F64:
  +o = O()
  +e = Bool.pick(Nat, pneg, Nat.sub(Nat.add(K(), 0n), Nat.add(pmag, Nat.mul(4n, f))), Nat.sub(Nat.add(K(), pmag), Nat.mul(4n, f)))
  Bool.pick(D.F64, Nat.is_gt(top, Nat.add(o, 1025n)), D.inf(neg), Bool.pick(D.F64, Nat.is_lt(top, Nat.sub(o, 1074n)), D.zero(neg), round(neg, m, e, False{})))

def hex.value(+neg: Bool, +m: List<&2, Nat>, +pneg: Bool, +pmag: Nat, +f: Nat) -> D.F64:
  +o = O()
  +b = Nat.add(o, DB.db.n.bits(m))
  +top = Bool.pick(Nat, pneg, Nat.sub(b, Nat.add(pmag, Nat.mul(4n, f))), Nat.sub(Nat.add(b, pmag), Nat.mul(4n, f)))
  Bool.pick(D.F64, DB.db.n.is0(m), D.zero(neg), hex.value.at(neg, m, pneg, pmag, f, top))

# after 0x: hex digits [. hex digits] [(p|P) [+-] digits], a hex digit at
# least; (value, length after the 0x), length 0 when there is none
def hex(+neg: Bool, +cs: List<&2, U32>) -> Got:
  +d1 = run(1, cs)
  +pt = U32.is_eq(at(cs, d1), 46)
  +d2 = Bool.pick(Nat, pt, run(1, skip(cs, Nat.add(d1, 1n))), 0n)
  +m = Nat.add(Nat.add(d1, d2), Bool.pick(Nat, pt, 1n, 0n))
  +el = exponent.len(112, skip(cs, m))
  +ex = take(skip(cs, m), el)
  +pneg = U32.is_eq(at(ex, 1n), 45)
  +pmag = dec.nat(ex, 0n)
  +mant = hex.nat(take(cs, m), [])
  Bool.pick(Got, Nat.is_eq(Nat.add(d1, d2), 0n), Got{D.zero(neg), 0n}, Got{hex.value(neg, mant, pneg, pmag, d2), Nat.add(m, el)})

# ---- nan(chars) ----

# strtoull(chars, NULL, 0) when it reads all of them: (value, whole?)
def ull.base(+cs: List<&2, U32>) -> U32:
  Bool.pick(U32, Bool.and(U32.is_eq(head(cs), 48), U32.is_eq(lower(at(cs, 1n)), 120)), 16, Bool.pick(U32, U32.is_eq(head(cs), 48), 8, 10))

def ull.digits(+b: U32, ds: List<&2, U32>, +acc: List<&2, Nat>) -> List<&2, Nat>:
  match ds:
    case Nil{}:
      acc
    case Con{+c, t}:
      ull.digits(b, t, DB.db.n.addk(DB.db.n.mulk(acc, U32.to_nat(b)), U32.to_nat(H.val(c))))

# the payload's two words: 51 low bits of the number, held at 2^64 - 1
def payload(+v: List<&2, Nat>) -> D.F64:
  +big = Bool.not(U32.is_eq(DB.db.n.cmp(v, DB.db.n.shl([1n], 64n)), 0))
  +lo = Bool.pick(U32, big, 4294967295, low(v))
  +hi = Bool.pick(U32, big, 524287, U32.and(low(drop2(v)), 524287))
  D.of_bits(U32.or(2146959360, hi), lo)

def nan.chars(+cs: List<&2, U32>) -> D.F64:
  +b = ull.base(cs)
  +s = Bool.pick(Nat, U32.is_eq(b, 16), 2n, 0n)
  +ds = skip(cs, s)
  +k = Bool.pick(U32, U32.is_eq(b, 16), 1, Bool.pick(U32, U32.is_eq(b, 8), 2, 0))
  +n = run(k, ds)
  +whole = Bool.and(Nat.is_eq(n, List.length(&2, U32, ds)), Bool.or(Nat.is_gt(n, 0n), U32.is_eq(b, 8)))
  +empty = Nat.is_eq(List.length(&2, U32, cs), 0n)
  Bool.pick(D.F64, Bool.and(whole, Bool.not(empty)), payload(ull.digits(b, ds, [])), D.nan())

# nan, then (chars) when they close: (NaN, length after the sign)
def nan.at(+neg: Bool, +cs: List<&2, U32>) -> Got:
  +n = run(3, skip(cs, 4n))
  +closed = Bool.and(U32.is_eq(at(cs, 3n), 40), U32.is_eq(at(cs, Nat.add(4n, n)), 41))
  +x = Bool.pick(D.F64, closed, nan.chars(take(skip(cs, 4n), n)), D.nan())
  Got{Bool.pick(D.F64, neg, D.neg(x), x), Bool.pick(Nat, closed, Nat.add(n, 5n), 3n)}

# ---- the prefix ----

def starts(+p: String, +cs: List<&2, U32>) -> Bool:
  same(H.codes(p), lowers(take(cs, String.length(p))))

def body.dec(+neg: Bool, +cs: List<&2, U32>) -> Got:
  +n = decimal.len(cs)
  Bool.pick(Got, Nat.is_eq(n, 0n), Got{D.zero(False{}), 0n}, Got{Maybe.default(&2, D.F64, number(take(cs, n), neg), D.nan()), n})

def body.hex(+neg: Bool, +cs: List<&2, U32>, r: Got) -> Got:
  match r:
    case Got{+x, +n}:
      Bool.pick(Got, Nat.is_eq(n, 0n), body.dec(neg, cs), Got{x, Nat.add(n, 2n)})

# the number after the sign: (value, length), length 0 when none
# (each way is worked out only when taken: a number's text never reaches
# the inf and nan code, nor they the number's)
def body.word(+neg: Bool, +cs: List<&2, U32>) -> Got:
  DB.db.if(Got, starts("infinity", cs), v => Got{D.inf(neg), 8n},
    v => DB.db.if(Got, starts("inf", cs), w => Got{D.inf(neg), 3n},
      w => DB.db.if(Got, starts("nan", cs), z => nan.at(neg, cs), z => Got{D.zero(False{}), 0n})))

def body(+neg: Bool, +cs: List<&2, U32>) -> Got:
  +c = head(cs)
  +hx = Bool.and(U32.is_eq(c, 48), U32.is_eq(lower(at(cs, 1n)), 120))
  DB.db.if(Got, Bool.or(is.dec(c), U32.is_eq(c, 46)),
    v => DB.db.if(Got, hx, w => body.hex(neg, cs, hex(neg, skip(cs, 2n))), w => body.dec(neg, cs)),
    v => body.word(neg, cs))

def strtod.at(+w: Nat, +s: Nat, r: Got) -> Got:
  match r:
    case Got{+x, +n}:
      Bool.pick(Got, Nat.is_eq(n, 0n), Got{D.zero(False{}), 0n}, Got{x, Nat.add(Nat.add(w, s), n)})

def strtod.signed(+w: Nat, +cs: List<&2, U32>) -> Got:
  +minus = U32.is_eq(head(cs), 45)
  +s = Bool.or(minus, U32.is_eq(head(cs), 43))
  strtod.at(w, Bool.pick(Nat, s, 1n, 0n), body(minus, skip(cs, Bool.pick(Nat, s, 1n, 0n))))

def strtod.blank(r: List<&2, U32> & Nat) -> Got:
  match r:
    case (+cs, +w):
      strtod.signed(w, cs)

def strtod(cs: List<&2, U32>) -> Got:
  strtod.blank(blank(cs, 0n))

def atof.of(r: Got) -> D.F64:
  match r:
    case Got{x, n}:
      x

def atof(cs: List<&2, U32>) -> D.F64:
  atof.of(strtod(cs))

# ---- atoi ----

# decimal digits as a big natural, held once past 2^63 (one more than
# LONG_MAX, the magnitude of LONG_MIN)
def long.digits(ds: List<&2, U32>, +acc: List<&2, Nat>) -> List<&2, Nat>:
  match ds:
    case Nil{}:
      acc
    case Con{+c, t}:
      +v = DB.db.n.addk(DB.db.n.mulk(acc, 10n), U32.to_nat(U32.sub(c, 48)))
      long.digits(t, Bool.pick(List<&2, Nat>, U32.is_eq(DB.db.n.cmp(v, DB.db.n.shl([1n], 63n)), 2), DB.db.n.addk(DB.db.n.shl([1n], 63n), 1n), v))

# (int) strtol: the magnitude, held at 2^63 - 1 (positive) or 2^63
# (negative), its low 32 bits negated when negative
def atoi.of(+neg: Bool, +v: List<&2, Nat>) -> U32:
  +cap = Bool.pick(List<&2, Nat>, neg, DB.db.n.shl([1n], 63n), DB.db.n.sub(DB.db.n.shl([1n], 63n), [1n]))
  +m = low(Bool.pick(List<&2, Nat>, U32.is_eq(DB.db.n.cmp(v, cap), 2), cap, v))
  Bool.pick(U32, neg, U32.sub(0, m), m)

def atoi.signed(+cs: List<&2, U32>) -> U32:
  +minus = U32.is_eq(head(cs), 45)
  +s = Bool.or(minus, U32.is_eq(head(cs), 43))
  +ds = skip(cs, Bool.pick(Nat, s, 1n, 0n))
  atoi.of(minus, long.digits(take(ds, run(0, ds)), []))

def atoi.blank(r: List<&2, U32> & Nat) -> U32:
  match r:
    case (+cs, w):
      atoi.signed(cs)

def atoi(cs: List<&2, U32>) -> U32:
  atoi.blank(blank(cs, 0n))

# ---- strtof ----
#
#   strtof(cs)  Got{x, n}: glibc's strtof, the float as its exact double,
#               the codes taken as strtod takes them: the decimal or
#               hexadecimal number rounded once to binary32 (nearest, ties
#               to even, subnormals, overflow to infinity). That is strtod's
#               double rounded again (cvtsd2ss) except where the double is
#               a midpoint of two floats and not the text's value (between
#               two floats no other double lies, so only there can a second
#               rounding go the wrong way): the text's exact value against
#               the double (big naturals) picks the side. A NaN's chars set
#               the low 22 bits of its payload (strtod's: the low 51), the
#               quiet bit kept, as glibc's strtof_nan does.
#   atoff(cs)   strtof(cs)'s number

# a signed exponent: negative?, its magnitude
type Pw is Data:
  Pw{neg: Bool, mag: Nat}

# a - b
def pw.sub(+a: Nat, +b: Nat) -> Pw:
  Bool.pick(Pw, Nat.is_ge(a, b), Pw{False{}, Nat.sub(a, b)}, Pw{True{}, Nat.sub(b, a)})

def pw.pos(p: Pw) -> Nat:
  match p:
    case Pw{+neg, +mag}:
      Bool.pick(Nat, neg, 0n, mag)

def pw.negs(p: Pw) -> Nat:
  match p:
    case Pw{+neg, +mag}:
      Bool.pick(Nat, neg, mag, 0n)

# a - b, both signed
def pw.minus(+a: Pw, +b: Pw) -> Pw:
  pw.sub(Nat.add(pw.pos(a), pw.negs(b)), Nat.add(pw.negs(a), pw.pos(b)))

# m 10^p10 2^p2, a text's magnitude exactly
type Ex is Data:
  Ex{m: List<&2, Nat>, p10: Pw, p2: Pw}

def exact.scan(s: Scan) -> Ex:
  match s:
    case Scan{p, +m, nd, +frac, +eneg, +ev, ne}:
      Ex{m, Bool.pick(Pw, eneg, Pw{True{}, Nat.add(ev, frac)}, pw.sub(ev, frac)), Pw{False{}, 0n}}

def exact.dec(+cs: List<&2, U32>) -> Ex:
  exact.scan(scan(take(cs, decimal.len(cs)), Scan{0, [], 0n, 0n, False{}, 0n, 0n}))

# after 0x, as hex reads it
def exact.hex(+cs: List<&2, U32>) -> Ex:
  +d1 = run(1, cs)
  +pt = U32.is_eq(at(cs, d1), 46)
  +d2 = Bool.pick(Nat, pt, run(1, skip(cs, Nat.add(d1, 1n))), 0n)
  +m = Nat.add(Nat.add(d1, d2), Bool.pick(Nat, pt, 1n, 0n))
  +ex = take(skip(cs, m), exponent.len(112, skip(cs, m)))
  +pmag = dec.nat(ex, 0n)
  +p2 = Bool.pick(Pw, U32.is_eq(at(ex, 1n), 45), Pw{True{}, Nat.add(pmag, Nat.mul(4n, d2))}, pw.sub(pmag, Nat.mul(4n, d2)))
  Ex{hex.nat(take(cs, m), []), Pw{False{}, 0n}, p2}

# the number after the sign (a finite one, not 0)
def exact.body(+cs: List<&2, U32>) -> Ex:
  +hx = Bool.and(U32.is_eq(head(cs), 48), U32.is_eq(lower(at(cs, 1n)), 120))
  +hn = Bool.pick(Nat, hx, run(1, skip(cs, 2n)), 0n)
  +hd = Bool.pick(Nat, hx, Bool.pick(Nat, U32.is_eq(at(cs, Nat.add(2n, hn)), 46), run(1, skip(cs, Nat.add(3n, hn))), 0n), 0n)
  DB.db.if(Ex, Bool.and(hx, Nat.is_gt(Nat.add(hn, hd), 0n)), v => exact.hex(skip(cs, 2n)), v => exact.dec(cs))

def exact.signed(+cs: List<&2, U32>) -> Ex:
  +s = Bool.or(U32.is_eq(head(cs), 45), U32.is_eq(head(cs), 43))
  exact.body(skip(cs, Bool.pick(Nat, s, 1n, 0n)))

def exact.blank(r: List<&2, U32> & Nat) -> Ex:
  match r:
    case (+cs, w):
      exact.signed(cs)

# |x| = q 2^e, x finite
def bin.q(+hi: U32, +lo: U32) -> List<&2, Nat>:
  +e = U32.and(U32.shrn(hi, 20n), 2047)
  +f = U32.and(hi, 1048575)
  +top = Bool.pick(U32, U32.is_eq(e, 0), f, U32.or(f, 1048576))
  DB.db.n.add(DB.db.n.shl(DB.db.n.of(U32.to_nat(top)), 32n), DB.db.n.of(U32.to_nat(lo)), 0n)

def bin.e(+hi: U32) -> Pw:
  +e = U32.to_nat(U32.and(U32.shrn(hi, 20n), 2047))
  Bool.pick(Pw, Nat.is_eq(e, 0n), Pw{True{}, 1074n}, pw.sub(e, 1075n))

# a 10^p (a on the left when p is not negative, else b)
def by10(+a: List<&2, Nat>, +b: List<&2, Nat>, p: Pw) -> List<&2, Nat> & List<&2, Nat>:
  match p:
    case Pw{+neg, +mag}:
      Bool.pick(List<&2, Nat> & List<&2, Nat>, neg, (a, DB.db.n.mul(b, DB.db.n.pow10(mag))), (DB.db.n.mul(a, DB.db.n.pow10(mag)), b))

def by2(r: List<&2, Nat> & List<&2, Nat>, p: Pw) -> U32:
  match r p:
    case (+a, +b) Pw{+neg, +mag}:
      Bool.pick(U32, neg, DB.db.n.cmp(a, DB.db.n.shl(b, mag)), DB.db.n.cmp(DB.db.n.shl(a, mag), b))

# the text's magnitude against |x|: 0 below, 1 equal, 2 above
def exact.cmp(v: Ex, +x: D.F64) -> U32:
  match v:
    case Ex{+m, +p10, +p2}:
      +hi = D.word_hi(x)
      by2(by10(m, bin.q(hi, D.word_lo(x)), p10), pw.minus(p2, bin.e(hi)))

# 2^128 - 2^103, the midpoint of FLT_MAX and 2^128 (cvtsd2ss: infinity)
def f32.top(+x: D.F64) -> Bool:
  +a = D.abs(x)
  Bool.and(U32.is_eq(D.word_hi(a), 1206910975), U32.is_eq(D.word_lo(a), 4026531840))

# x a midpoint: of f (x rounded) and the float returned
def f32.other(+x: D.F64, +f: D.F64) -> Maybe<&2, D.F64>:
  +x2 = D.add(x, x)
  +h = D.sub(x2, f)
  +mid = Bool.and(Bool.not(D.eq(h, f)), Bool.and(D.eq(F3.round(h), h), D.eq(D.add(f, h), x2)))
  Bool.pick(Maybe<&2, D.F64>, f32.top(x), Some{F3.of_bits(U32.or(U32.and(F3.to_bits(x), 2147483648), 2139095039))}, Bool.pick(Maybe<&2, D.F64>, mid, Some{h}, None{}))

def f32.side(+c: U32, +f: D.F64, +o: D.F64) -> D.F64:
  +big = D.lt(D.abs(f), D.abs(o))
  Bool.pick(D.F64, U32.is_eq(c, 1), f, Bool.pick(D.F64, U32.is_eq(c, 2), Bool.pick(D.F64, big, o, f), Bool.pick(D.F64, big, f, o)))

def f32.pick(m: Maybe<&2, D.F64>, +cs: List<&2, U32>, +x: D.F64, +f: D.F64) -> D.F64:
  match m:
    case None{}:
      f
    case Some{+o}:
      f32.side(exact.cmp(exact.blank(blank(cs, 0n)), x), f, o)

# a NaN's sign and the low 22 bits of its payload, quiet
def f32.nan(+x: D.F64) -> D.F64:
  F3.of_bits(U32.or(U32.or(U32.and(D.word_hi(x), 2147483648), 2143289344), U32.and(D.word_lo(x), 4194303)))

def f32.of(+cs: List<&2, U32>, +x: D.F64) -> D.F64:
  +f = F3.round(x)
  Bool.pick(D.F64, D.is_nan(x), f32.nan(x), f32.pick(f32.other(x, f), cs, x, f))

def strtof.at(+cs: List<&2, U32>, r: Got) -> Got:
  match r:
    case Got{+x, +n}:
      Got{f32.of(cs, x), n}

def strtof(+cs: List<&2, U32>) -> Got:
  strtof.at(cs, strtod(cs))

def atoff(+cs: List<&2, U32>) -> D.F64:
  atof.of(strtof(cs))
